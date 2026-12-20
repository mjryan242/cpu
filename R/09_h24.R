# 09_h24.R
# Main local projections extended to h = 0..24: full sample without a COVID control vs the baseline
# (COVID dummy at the outcome date), CPU ordered first and CPU ordered last. Same specification as
# 04_phaseB.R / 05_fig_covid_control.R; only the horizon changes. The sample shrinks as h grows
# (about 74 observations at h = 24 against 49 regressors in the CPU-last version), so bands widen.

source(file.path("R", "lp_functions.R"))
source(file.path("R", "plot_functions.R"))
pb <- read.csv(file.path("data", "panel_b.csv"))

ctrlB    <- c("epu", "dairy_w", "gdp", "infl", "ocr")
cum_vars <- c("gdp_ag", "gdp_foodbev")
outs     <- c("ag_invint", "ag_activity", "ag_export", "gdp_ag", "gdp_foodbev")
key      <- outs[1:4]
labs <- c(ag_invint = "Ag investment intentions (net %)", ag_activity = "Ag own-activity expectations (net %)",
          ag_export = "Ag export intentions (net %)", gdp_ag = "Agriculture GDP, cumulative (% level)",
          gdp_foodbev = "Food & beverage manufacturing GDP, cumulative (% level)")
H <- 24

run <- function(contemp_extra = NULL, covid = TRUE)
  setNames(lapply(outs, function(s)
    lp_la(pb, s, "cpu", lagvars = c(ctrlB, s, "drought"), p = 5, H = H,
          cumulative = s %in% cum_vars, contemp = unique(c("drought", contemp_extra)),
          outcome_exog = if (covid) "covid" else NULL)), outs)
res <- list(first = list(`Full sample, no COVID control` = run(covid = FALSE),
                         `Baseline: COVID dummy at outcome date` = run()),
            last  = list(`Full sample, no COVID control` = run(ctrlB, covid = FALSE),
                         `Baseline: COVID dummy at outcome date` = run(ctrlB)))
order_txt <- c(first = "CPU ordered first",
               last = "CPU ordered last (contemporaneous EPU, dairy, GDP, inflation and OCR controlled for)")

tabs <- list()
for (o in names(res)) {
  note <- sprintf(paste("Per 1-SD of the CPU index, h = 0-24. Lag-augmented LP, p = 5, HC3; controls: EPU, world dairy",
                        "prices, GDP, inflation, OCR, drought; %s. Baseline adds the COVID lockdown dummy aligned with",
                        "the outcome date. Dark band 68%%, light band 90%%."), order_txt[o])
  pair <- function(s) {
    rs <- lapply(res[[o]], `[[`, s)
    yl <- range(unlist(lapply(rs, function(r) c(r$lo90, r$hi90))))
    Map(function(r, nm) plot_irf(r, sprintf("%s\n%s", labs[s], nm)) + coord_cartesian(ylim = yl) +
          scale_x_continuous(breaks = seq(0, H, 4)), rs, names(rs))
  }
  sfx <- if (o == "last") "_cpulast" else ""
  save_panel(unlist(lapply(key, pair), recursive = FALSE),
             file.path("output", "figures", sprintf("fig_B_h24_covid_control%s.png", sfx)),
             ncol = 2, width = 9, height = 13, caption = note)
  save_panel(pair("gdp_foodbev"), file.path("output", "figures", sprintf("fig_B_h24_foodbev%s.png", sfx)),
             ncol = 2, width = 9, height = 4.2, caption = note)
  tabs[[o]] <- do.call(rbind, lapply(outs, function(s) do.call(rbind, lapply(names(res[[o]]), function(nm)
    cbind(ordering = o, series = s, version = nm, res[[o]][[nm]][[s]][, c("h", "beta", "se", "lo90", "hi90", "lo68", "hi68", "nobs")])))))
  cat(sprintf("\n=== %s, h0-24 ===\n", order_txt[o]))
  for (s in outs) for (nm in names(res[[o]])) { r <- res[[o]][[nm]][[s]]
    cat(sprintf("%-12s %-38s trough %7.2f at h%-2d  h24 %7.2f  sig90: %-16s sig68: %s\n", s, nm, min(r$beta),
                r$h[which.min(r$beta)], r$beta[r$h == H], paste(r$h[r$hi90 < 0 | r$lo90 > 0], collapse = ","),
                paste(r$h[r$hi68 < 0 | r$lo68 > 0], collapse = ","))) }
}
tab <- do.call(rbind, tabs)
num <- sapply(tab, is.numeric); tab[num] <- lapply(tab[num], round, 2)
write.csv(tab, file.path("output", "tables", "B_h24_irfs.csv"), row.names = FALSE)
cat(sprintf("\nnobs at h = 24: %s\n", paste(unique(tab$nobs[tab$h == H]), collapse = ", ")))
