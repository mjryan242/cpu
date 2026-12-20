# 11_fx_control.R
# Baseline model (h = 0..12, COVID dummy at the outcome date, CPU ordered first) with an exchange-rate
# control added to W.
#
# The RBNZ TWI is not in the panel, so we use an exchange rate implied by the ANZ Commodity Price Index.
# ANZ publishes the same commodity basket in world-price terms (foreign currency) and in NZD terms, so
#   NZD index / world index = foreign currency per NZD (inverted),
#   fx_t = 100 * dlog(world index / NZD index) = comm_w - comm_n   (positive = NZD appreciation).
# The all-commodity indices are used because the basket is identical in both currencies.
# Check: the same construction with ANZ's US$ index tracks the NZD/USD rate.

source(file.path("R", "lp_functions.R"))
source(file.path("R", "plot_functions.R"))
suppressMessages(library(sandwich))
pb <- read.csv(file.path("data", "panel_b.csv"))

pb$fx <- pb$comm_w - pb$comm_n

# ---- sanity checks on the implied rate -------------------------------------------------
cp <- read.csv(file.path("..", "final", "commodity prices.csv"), skip = 3, header = FALSE,
               check.names = FALSE, fileEncoding = "UTF-8-BOM")
mon <- match(sub("-.*", "", cp[, 1]), c("Jan","Feb","Mar","Apr","May","Jun","Jul","Aug","Sept","Oct","Nov","Dec"))
yy  <- as.integer(sub(".*-", "", cp[, 1])); yy <- ifelse(yy >= 50, 1900 + yy, 2000 + yy)
cpm <- data.frame(year = yy, q = (mon - 1) %/% 3 + 1, w = as.numeric(cp[, 2]), usd = as.numeric(cp[, 8]),
                  n = as.numeric(cp[, 11]))
cpq <- aggregate(cbind(w, usd, n) ~ year + q, data = cpm, FUN = mean)
cpq <- cpq[order(cpq$year, cpq$q), ]
cpq$quarter <- sprintf("%d Q%d", cpq$year, cpq$q)
cpq$fx_basket <- c(NA, 100 * diff(log(cpq$w / cpq$n)))
cpq$fx_usd    <- c(NA, 100 * diff(log(cpq$usd / cpq$n)))
chk <- merge(pb[, c("quarter", "fx")], cpq[, c("quarter", "fx_basket", "fx_usd")], by = "quarter")
chk <- chk[order(chk$quarter), ]
est <- !is.na(pb$cpu) & !is.na(pb$fx)
cat(sprintf("Implied rate: %d estimation quarters, mean %.2f%%, sd %.2f%%\n", sum(est), mean(pb$fx[est]), sd(pb$fx[est])))
cat(sprintf("corr(fx, basket rebuilt from raw) = %.3f; corr(fx, implied NZD/USD) = %.3f\n",
            cor(chk$fx, chk$fx_basket, use = "complete"), cor(chk$fx, chk$fx_usd, use = "complete")))
cat("Known episodes (q/q %, + = NZD appreciation):\n")
print(chk[chk$quarter %in% c("2008 Q3", "2008 Q4", "2009 Q2", "2009 Q3", "2011 Q2", "2015 Q3", "2020 Q1", "2022 Q3"), ],
      row.names = FALSE, digits = 3)
cat(sprintf("corr(fx, cpu) = %.2f; corr(fx, dairy_w) = %.2f\n",
            cor(pb$fx[est], pb$cpu[est]), cor(pb$fx[est], pb$dairy_w[est])))

# ---- models ----------------------------------------------------------------------------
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

versions <- list(`Baseline` = ctrlB, `Baseline + exchange rate` = c(ctrlB, "fx"))
res <- lapply(versions, run)

# ---- figure: baseline vs baseline + FX, common y-axis per outcome ------------------------
pair <- function(s) {
  rs <- lapply(res, function(r) r[[s]])
  yl <- range(unlist(lapply(rs, function(r) c(r$lo90, r$hi90))))
  Map(function(r, nm) plot_irf(r, sprintf("%s\n%s", labs[s], nm)) + coord_cartesian(ylim = yl), rs, names(res))
}
note <- paste("Per 1-SD of the CPU index. Lag-augmented LP, p = 5, HC3, h = 0-12; controls: EPU, world dairy prices,",
              "GDP, inflation, OCR, drought; COVID dummy at the outcome date; CPU ordered first. Right column adds the",
              "exchange rate implied by the ANZ commodity index (world-price / NZD terms), 5 lags. Dark band 68%, light band 90%.")
suppressMessages(save_panel(unlist(lapply(outs, pair), recursive = FALSE),
                            file.path("output", "figures", "fig_B_fx_control.png"),
                            ncol = 2, width = 9, height = 16, caption = note))

# ---- tables ----------------------------------------------------------------------------
tab <- do.call(rbind, lapply(outs, function(s) do.call(rbind, Map(function(r, nm)
  cbind(series = s, version = nm, r[[s]][, c("h", "beta", "se", "lo90", "hi90", "lo68", "hi68", "nobs")]),
  res, names(res)))))
num <- sapply(tab, is.numeric); tab[num] <- lapply(tab[num], round, 2)
write.csv(tab, file.path("output", "tables", "B_fx_control_irfs.csv"), row.names = FALSE)

pt <- do.call(rbind, Map(function(ctrl, nm) cbind(version = nm, pool(ctrl)), versions, names(versions)))
write.csv(pt, file.path("output", "tables", "B_fx_control_pooled_h2_5.csv"), row.names = FALSE)

cat("\n=== Baseline vs baseline + exchange rate (h0-12) ===\n")
for (s in outs) for (nm in names(res)) { r <- tab[tab$series == s & tab$version == nm, ]
  cat(sprintf("%-12s %-26s trough %7.2f at h%-2d sig90: %-12s sig68: %s\n", s, nm, min(r$beta), r$h[which.min(r$beta)],
              paste(r$h[r$hi90 < 0 | r$lo90 > 0], collapse = ","), paste(r$h[r$hi68 < 0 | r$lo68 > 0], collapse = ","))) }
cat("\n=== Pooled h2-5 ===\n"); print(pt, row.names = FALSE, digits = 3)

# ---- response OF the exchange rate to a CPU shock ---------------------------------------
# Cumulative log change in the implied NZD rate (% level, + = appreciation). Same baseline system:
# W = [CPU, EPU, dairy, GDP, inflation, OCR, fx], drought contemp + lags; with and without COVID dummy.
fx_run <- function(covid) lp_la(pb, "fx", "cpu", lagvars = c(ctrlB, "fx", "drought"), p = 5, H = 12,
                                cumulative = TRUE, contemp = "drought", outcome_exog = if (covid) "covid" else NULL)
fx_res <- list(`Full sample, no COVID control` = fx_run(FALSE), `Baseline: COVID dummy at outcome date` = fx_run(TRUE))
yl <- range(unlist(lapply(fx_res, function(r) c(r$lo90, r$hi90))))
fx_note <- paste("Per 1-SD of the CPU index. Cumulative % change in the NZD exchange rate implied by the ANZ commodity index",
                 "(+ = appreciation). Lag-augmented LP, p = 5, HC3; controls: EPU, world dairy prices, GDP, inflation, OCR,",
                 "drought; CPU ordered first. Dark band 68%, light band 90%.")
suppressMessages(save_panel(Map(function(r, nm) plot_irf(r, sprintf("NZD exchange rate, cumulative (%% level)\n%s", nm)) +
                                  coord_cartesian(ylim = yl), fx_res, names(fx_res)),
                            file.path("output", "figures", "fig_B_fx_response.png"),
                            ncol = 2, width = 9, height = 4.4, caption = fx_note))
fxt <- do.call(rbind, Map(function(r, nm) cbind(version = nm, r[, c("h", "beta", "se", "lo90", "hi90", "lo68", "hi68", "nobs")]),
                          fx_res, names(fx_res)))
num <- sapply(fxt, is.numeric); fxt[num] <- lapply(fxt[num], round, 2)
write.csv(fxt, file.path("output", "tables", "B_fx_response_irfs.csv"), row.names = FALSE)
fxp <- do.call(rbind, lapply(c(FALSE, TRUE), function(cv) cbind(covid = cv,
  lp_pooled(pb, "fx", "cpu", lagvars = c(ctrlB, "fx", "drought"), p = 5, hs = 2:5, cumulative = TRUE,
            contemp = "drought", outcome_exog = if (cv) "covid" else NULL))))
cat("\n=== Response of the implied NZD exchange rate (cumulative %) ===\n"); print(fxt, row.names = FALSE)
cat("\nPooled h2-5:\n"); print(fxp, row.names = FALSE, digits = 3)
