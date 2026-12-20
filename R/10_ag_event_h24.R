# 10_ag_event_h24.R
# Agricultural climate-policy events as the shock (as in 08_narrative_ag.R part (b)), extended to
# h = 0..24. Shocks: any agricultural event (0/1, 9 events) and signed (+1 uncertainty-raising,
# 4 events; -1 resolving, 5 events). Lags of the event variable, CPU, EPU, world dairy prices, GDP,
# inflation, OCR and the outcome; drought current and lagged. Full sample and COVID-dummy baseline.

source(file.path("R", "lp_functions.R"))
source(file.path("R", "plot_functions.R"))
pb <- read.csv(file.path("data", "panel_b.csv"))
ev <- read.csv(file.path("data", "narrative_events.csv"))

ctrlB    <- c("epu", "dairy_w", "gdp", "infl", "ocr")
cum_vars <- c("gdp_ag", "gdp_foodbev")
outs     <- c("cpu", "ag_invint", "ag_activity", "ag_export", "gdp_ag")
labs <- c(cpu = "CPU index (SD)", ag_invint = "Ag investment intentions (net %)",
          ag_activity = "Ag own-activity expectations (net %)", ag_export = "Ag export intentions (net %)",
          gdp_ag = "Agriculture GDP, cumulative (% level)")
H <- 24

qid <- pb$year * 10 + pb$qtr; eq <- ev$year * 10 + ev$qtr
pb$agA <- as.numeric(qid %in% eq[ev$agri == 1])
pb$agS <- as.numeric(qid %in% eq[ev$agri == 1 & ev$type == "U"]) - as.numeric(qid %in% eq[ev$agri == 1 & ev$type == "R"])
pb[is.na(pb$cpu), c("agA", "agS")] <- NA

run_ev <- function(shock, covid)
  setNames(lapply(outs, function(s)
    lp_la(pb, s, shock, lagvars = unique(c("cpu", ctrlB, s, "drought")), p = 5, H = H,
          cumulative = s %in% cum_vars, contemp = "drought",
          outcome_exog = if (covid) "covid" else NULL)), outs)
vnames <- c("Full sample, no COVID control", "Baseline: COVID dummy at outcome date")
EV <- list(any    = setNames(list(run_ev("agA", FALSE), run_ev("agA", TRUE)), vnames),
           signed = setNames(list(run_ev("agS", FALSE), run_ev("agS", TRUE)), vnames))

common <- paste("h = 0-24. Lag-augmented LP, p = 5, HC3; lags of the event variable, CPU, EPU, world dairy prices, GDP,",
                "inflation, OCR and the outcome; drought current and lagged. Baseline adds the COVID dummy at the",
                "outcome date. Dark band 68%, light band 90%.")
spec <- list(any    = list(file = "fig_N_ag_event_irfs_any_h24.png", xlab = "Quarters after an agricultural climate-policy event",
                           cap = paste("Response to an agricultural climate-policy event quarter (0/1; 9 events).", common)),
             signed = list(file = "fig_N_ag_event_irfs_signed_h24.png", xlab = "Quarters after an uncertainty-raising agricultural event",
                           cap = paste("Response to a signed agricultural climate-policy event (+1 uncertainty-raising, 4 events;",
                                       "-1 resolving, 5 events).", common)))
tabs <- list()
for (k in names(EV)) {
  pair <- function(s) {
    rs <- lapply(EV[[k]], `[[`, s)
    yl <- range(unlist(lapply(rs, function(r) c(r$lo90, r$hi90))))
    Map(function(r, nm) plot_irf(r, sprintf("%s\n%s", labs[s], nm)) + coord_cartesian(ylim = yl) +
          scale_x_continuous(breaks = seq(0, H, 4)) + labs(x = spec[[k]]$xlab), rs, names(rs))
  }
  suppressMessages(save_panel(unlist(lapply(outs, pair), recursive = FALSE), file.path("output", "figures", spec[[k]]$file),
                              ncol = 2, width = 9, height = 15.5, caption = spec[[k]]$cap))
  tabs[[k]] <- do.call(rbind, lapply(outs, function(s) do.call(rbind, lapply(vnames, function(nm)
    cbind(shock = k, series = s, version = nm, EV[[k]][[nm]][[s]][, c("h", "beta", "se", "lo90", "hi90", "lo68", "hi68", "nobs")])))))
  cat(sprintf("\n=== %s agricultural-event shock, h0-24 ===\n", k))
  for (s in outs) for (nm in vnames) { r <- EV[[k]][[nm]][[s]]
    cat(sprintf("%-12s %-38s peak %7.2f at h%-2d  sig90: %-16s sig68: %s\n", s, nm, r$beta[which.max(abs(r$beta))],
                r$h[which.max(abs(r$beta))], paste(r$h[r$hi90 < 0 | r$lo90 > 0], collapse = ","),
                paste(r$h[r$hi68 < 0 | r$lo68 > 0], collapse = ","))) }
}
tab <- do.call(rbind, tabs)
num <- sapply(tab, is.numeric); tab[num] <- lapply(tab[num], round, 2)
write.csv(tab, file.path("output", "tables", "N_ag_event_irfs_h24.csv"), row.names = FALSE)
cat(sprintf("\nnobs at h = 24: %s\n", paste(unique(tab$nobs[tab$h == H]), collapse = ", ")))
