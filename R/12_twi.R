# 12_twi.R
# Exchange-rate checks with the official RBNZ trade-weighted index (TWI-17), replacing the ANZ-implied
# rate used in 11_fx_control.R.
#   Source: RBNZ table B1, monthly exchange rates and TWI (data/raw_new/rbnz_hb1_monthly.xlsx),
#           series EXRT.MS41.NZB17 (nominal TWI-17) and EXRT.MR41.NZB17 (real TWI).
#   twi_t = 100 * dlog(quarterly average nominal TWI)   (positive = NZD appreciation)
# (1) Baseline model (h = 0..12, COVID dummy at the outcome date, CPU first) with the TWI added to W.
# (2) Response of the TWI itself to a CPU shock (cumulative % level), full sample and baseline.

source(file.path("R", "lp_functions.R"))
source(file.path("R", "plot_functions.R"))
suppressMessages({library(sandwich); library(readxl)})
pb <- read.csv(file.path("data", "panel_b.csv"))

# ---- build quarterly TWI ----------------------------------------------------------------
tw <- as.data.frame(read_excel(file.path("data", "raw_new", "rbnz_hb1_monthly.xlsx"), sheet = "Data",
                               col_names = FALSE, .name_repair = "minimal"))
stopifnot(tw[5, 2] == "EXRT.MS41.NZB17", tw[5, 3] == "EXRT.MR41.NZB17")
tw <- tw[-(1:5), 1:3]; names(tw) <- c("date", "twi_n", "twi_r")
tw[] <- lapply(tw, as.numeric)
tw$date <- as.Date(tw$date, origin = "1899-12-30")
tw$year <- as.integer(format(tw$date, "%Y")); tw$q <- (as.integer(format(tw$date, "%m")) - 1) %/% 3 + 1
agg <- function(v) { d <- tw[!is.na(tw[[v]]), ]
  a <- aggregate(d[[v]], by = list(year = d$year, q = d$q), FUN = function(x) c(m = mean(x), n = length(x)))
  a <- data.frame(year = a$year, q = a$q, m = a$x[, "m"], n = a$x[, "n"]); a <- a[order(a$year, a$q), ]
  a$g <- c(NA, 100 * diff(log(a$m))); a$g[a$n < 3] <- NA          # complete quarters only
  setNames(data.frame(sprintf("%d Q%d", a$year, a$q), a$g), c("quarter", v)) }
twq <- merge(agg("twi_n"), agg("twi_r"), by = "quarter", all = TRUE)
names(twq) <- c("quarter", "twi", "twi_real")
pb <- merge(pb, twq, by = "quarter", all.x = TRUE)
pb <- pb[order(pb$year, pb$qtr), ]
pb$fx_implied <- pb$comm_w - pb$comm_n

est <- !is.na(pb$cpu)
stopifnot(!anyNA(pb$twi[est]))
cat(sprintf("TWI: %d estimation quarters, mean %.2f%%, sd %.2f%% (implied ANZ rate sd %.2f%%)\n",
            sum(est), mean(pb$twi[est]), sd(pb$twi[est]), sd(pb$fx_implied[est])))
cat(sprintf("corr(TWI, implied ANZ rate) = %.3f; corr(TWI, real TWI) = %.3f; corr(TWI, cpu) = %.2f; corr(TWI, dairy_w) = %.2f\n",
            cor(pb$twi[est], pb$fx_implied[est]), cor(pb$twi[est], pb$twi_real[est], use = "complete"),
            cor(pb$twi[est], pb$cpu[est]), cor(pb$twi[est], pb$dairy_w[est])))
print(pb[pb$quarter %in% c("2008 Q4", "2009 Q2", "2015 Q3", "2020 Q1"), c("quarter", "twi", "fx_implied")], row.names = FALSE, digits = 3)

# ---- (1) baseline with TWI control --------------------------------------------------------
outs     <- c("ag_invint", "ag_activity", "ag_export", "gdp_ag", "gdp_foodbev")
cum_vars <- c("gdp_ag", "gdp_foodbev")
ctrlB    <- c("epu", "dairy_w", "gdp", "infl", "ocr")
labs <- c(ag_invint = "Ag investment intentions (net %)", ag_activity = "Ag own-activity expectations (net %)",
          ag_export = "Ag export intentions (net %)", gdp_ag = "Agriculture GDP, cumulative (% level)",
          gdp_foodbev = "Food & beverage mfg GDP, cumulative (% level)")
run <- function(ctrl) setNames(lapply(outs, function(s)
  lp_la(pb, s, "cpu", lagvars = c(ctrl, s, "drought"), p = 5, H = 12,
        cumulative = s %in% cum_vars, contemp = "drought", outcome_exog = "covid")), outs)
pool <- function(ctrl) do.call(rbind, lapply(outs, function(s)
  lp_pooled(pb, s, "cpu", lagvars = c(ctrl, s, "drought"), p = 5, hs = 2:5,
            cumulative = s %in% cum_vars, contemp = "drought", outcome_exog = "covid")))

versions <- list(`Baseline` = ctrlB, `Baseline + TWI` = c(ctrlB, "twi"))
res <- lapply(versions, run)
pair <- function(s) {
  rs <- lapply(res, function(r) r[[s]])
  yl <- range(unlist(lapply(rs, function(r) c(r$lo90, r$hi90))))
  Map(function(r, nm) plot_irf(r, sprintf("%s\n%s", labs[s], nm)) + coord_cartesian(ylim = yl), rs, names(res))
}
note <- paste("Per 1-SD of the CPU index. Lag-augmented LP, p = 5, HC3, h = 0-12; controls: EPU, world dairy prices,",
              "GDP, inflation, OCR, drought; COVID dummy at the outcome date; CPU ordered first. Right column adds the",
              "RBNZ nominal TWI-17 (quarterly % change), 5 lags. Dark band 68%, light band 90%.")
suppressMessages(save_panel(unlist(lapply(outs, pair), recursive = FALSE),
                            file.path("output", "figures", "fig_B_twi_control.png"),
                            ncol = 2, width = 9, height = 16, caption = note))
tab <- do.call(rbind, lapply(outs, function(s) do.call(rbind, Map(function(r, nm)
  cbind(series = s, version = nm, r[[s]][, c("h", "beta", "se", "lo90", "hi90", "lo68", "hi68", "nobs")]),
  res, names(res)))))
num <- sapply(tab, is.numeric); tab[num] <- lapply(tab[num], round, 2)
write.csv(tab, file.path("output", "tables", "B_twi_control_irfs.csv"), row.names = FALSE)
pv <- c(versions, list(`Baseline + real TWI` = c(ctrlB, "twi_real"), `Baseline + implied ANZ rate` = c(ctrlB, "fx_implied")))
pt <- do.call(rbind, Map(function(ctrl, nm) cbind(version = nm, pool(ctrl)), pv, names(pv)))
write.csv(pt, file.path("output", "tables", "B_twi_control_pooled_h2_5.csv"), row.names = FALSE)

cat("\n=== Baseline vs baseline + TWI (h0-12) ===\n")
for (s in outs) for (nm in names(res)) { r <- tab[tab$series == s & tab$version == nm, ]
  cat(sprintf("%-12s %-16s trough %7.2f at h%-2d sig90: %-12s sig68: %s\n", s, nm, min(r$beta), r$h[which.min(r$beta)],
              paste(r$h[r$hi90 < 0 | r$lo90 > 0], collapse = ","), paste(r$h[r$hi68 < 0 | r$lo68 > 0], collapse = ","))) }
cat("\n=== Pooled h2-5 ===\n"); print(pt, row.names = FALSE, digits = 3)

# ---- (2) response of the TWI to a CPU shock -----------------------------------------------
tw_run <- function(v, covid) lp_la(pb, v, "cpu", lagvars = c(ctrlB, v, "drought"), p = 5, H = 12,
                                   cumulative = TRUE, contemp = "drought", outcome_exog = if (covid) "covid" else NULL)
tw_res <- list(`Full sample, no COVID control` = tw_run("twi", FALSE), `Baseline: COVID dummy at outcome date` = tw_run("twi", TRUE))
yl <- range(unlist(lapply(tw_res, function(r) c(r$lo90, r$hi90))))
tw_note <- paste("Per 1-SD of the CPU index. Cumulative % change in the RBNZ nominal TWI-17 (+ = NZD appreciation).",
                 "Lag-augmented LP, p = 5, HC3; controls: EPU, world dairy prices, GDP, inflation, OCR, drought;",
                 "CPU ordered first. Dark band 68%, light band 90%.")
suppressMessages(save_panel(Map(function(r, nm) plot_irf(r, sprintf("NZD trade-weighted index, cumulative (%% level)\n%s", nm)) +
                                  coord_cartesian(ylim = yl), tw_res, names(tw_res)),
                            file.path("output", "figures", "fig_B_twi_response.png"),
                            ncol = 2, width = 9, height = 4.4, caption = tw_note))
twt <- do.call(rbind, Map(function(r, nm) cbind(version = nm, r[, c("h", "beta", "se", "lo90", "hi90", "lo68", "hi68", "nobs")]),
                          tw_res, names(tw_res)))
num <- sapply(twt, is.numeric); twt[num] <- lapply(twt[num], round, 2)
write.csv(twt, file.path("output", "tables", "B_twi_response_irfs.csv"), row.names = FALSE)
twp <- do.call(rbind, lapply(c("twi", "twi_real"), function(v) do.call(rbind, lapply(c(FALSE, TRUE), function(cv)
  cbind(covid = cv, lp_pooled(pb, v, "cpu", lagvars = c(ctrlB, v, "drought"), p = 5, hs = 2:5, cumulative = TRUE,
                              contemp = "drought", outcome_exog = if (cv) "covid" else NULL))))))
write.csv(twp, file.path("output", "tables", "B_twi_response_pooled_h2_5.csv"), row.names = FALSE)
cat("\n=== Response of the TWI (cumulative %) ===\n"); print(twt[, c("version", "h", "beta", "se", "lo90", "hi90", "lo68", "hi68")], row.names = FALSE)
cat("\nPooled h2-5:\n"); print(twp, row.names = FALSE, digits = 3)

# ---- paper figures (no embedded caption; captions live in paper/main.tex) -----------------------
dir.create(file.path("paper", "figures"), recursive = TRUE, showWarnings = FALSE)
suppressMessages(save_panel(unlist(lapply(c("ag_invint", "ag_activity"), pair), recursive = FALSE),
                            file.path("paper", "figures", "fig_B_twi_control.png"), ncol = 2, width = 9, height = 6.4))
suppressMessages(save_panel(Map(function(r, nm) plot_irf(r, sprintf("NZD trade-weighted index (%% level)\n%s", nm)) +
                                  coord_cartesian(ylim = yl), tw_res, names(tw_res)),
                            file.path("paper", "figures", "fig_B_twi_response.png"), ncol = 2, width = 9, height = 3.6))
