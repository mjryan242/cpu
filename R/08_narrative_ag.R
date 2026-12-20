# 08_narrative_ag.R
# Narrative checks restricted to the agriculture-specific events (agri == 1 in
# data/narrative_events.csv): the six decisions named in the introduction (intro == 1) plus the
# 2022Q2 He Waka Eke Noa recommendations, the 2022Q4 government pricing proposal and the 2024Q2
# disestablishment of He Waka Eke Noa. Nine quarters: four uncertainty-raising (U), five resolving (R).
#
# (a) Does the index move with agricultural policy decisions?
#     - CPU innovations on agriculture-event indicators (any; U and R separately; the six
#       introduction decisions), the remaining non-agricultural events, drought, dairy-collapse
#       and GFC quarters (HC3).
#     - Leave-one-agriculture-event-out (observation excluded), then all nine together; pooled
#       h = 2..5 estimates of the baseline CPU effect.
# (b) Agriculture events as the shock: lag-augmented LP with lags of the event variable, CPU and
#     the baseline controls. Shocks: any agricultural event (0/1) and signed (U = +1, R = -1).
#     Full sample and COVID-dummy baseline.

source(file.path("R", "lp_functions.R"))
source(file.path("R", "plot_functions.R"))
suppressMessages(library(sandwich))
pb <- read.csv(file.path("data", "panel_b.csv"))
ev <- read.csv(file.path("data", "narrative_events.csv"))

ctrlB    <- c("epu", "dairy_w", "gdp", "infl", "ocr")
key      <- c("ag_invint", "ag_activity", "ag_export", "gdp_ag")
cum_vars <- c("gdp_ag", "gdp_foodbev", "gdp")
labs <- c(cpu = "CPU index (SD)", ag_invint = "Ag investment intentions (net %)",
          ag_activity = "Ag own-activity expectations (net %)", ag_export = "Ag export intentions (net %)",
          gdp_ag = "Agriculture GDP, cumulative (% level)")

# ---- indicators ----------------------------------------------------------------------------
qid <- pb$year * 10 + pb$qtr
eq  <- ev$year * 10 + ev$qtr
ind <- function(sel) as.numeric(qid %in% eq[sel])
pb$agA   <- ind(ev$agri == 1)
pb$agU   <- ind(ev$agri == 1 & ev$type == "U")
pb$agR   <- ind(ev$agri == 1 & ev$type == "R")
pb$agS   <- pb$agU - pb$agR
pb$intro <- ind(ev$intro == 1)
pb$other <- ind(ev$agri == 0)
est <- !is.na(pb$cpu)
pb[!est, c("agA", "agU", "agR", "agS", "intro", "other")] <- NA

de <- read.csv(file.path("data", "raw_new", "drought_episodes_RBNZ_AN2026_fig3.csv"))
dq <- unlist(lapply(as.integer(substr(de$bar_start, 1, 4)), function(y) c(y * 10 + 4, (y + 1) * 10 + 1)))
pb$drought_ep  <- as.numeric(qid %in% dq)
thr <- quantile(pb$dairy_w[est], 0.10, na.rm = TRUE)
pb$dairy_crash <- as.numeric(!is.na(pb$dairy_w) & pb$dairy_w <= thr)
pb$gfc <- as.numeric(qid %in% c(20084, 20091))

# ---- (a1) innovations ------------------------------------------------------------------------
Xi <- data.frame(cpu = pb$cpu, drought_t = pb$drought)
for (v in c("cpu", ctrlB, "drought")) for (l in 1:5) Xi[[paste0(v, "_L", l)]] <- shift_vec(pb[[v]], l)
ok <- complete.cases(Xi)
pb$innov_sd <- NA; pb$innov_sd[ok] <- resid(lm(cpu ~ ., Xi[ok, ])); pb$innov_sd <- pb$innov_sd / sd(pb$innov_sd, na.rm = TRUE)

comp <- "+ other + drought_ep + dairy_crash + gfc"
models <- c(`Any agricultural event` = paste("innov_sd ~ agA", comp),
            `Agricultural U and R separately` = paste("innov_sd ~ agU + agR", comp),
            `Six introduction decisions` = paste("innov_sd ~ intro + other + drought_ep + dairy_crash + gfc"))
IT <- do.call(rbind, lapply(names(models), function(m) {
  f <- lm(as.formula(models[m]), data = pb); V <- vcovHC(f, type = "HC3")
  r <- data.frame(model = m, term = names(coef(f)), coef = coef(f), se = sqrt(diag(V)))
  r$t <- r$coef / r$se; r$p <- 2 * pnorm(-abs(r$t))
  r$n_quarters <- sapply(r$term, function(v) if (v == "(Intercept)") sum(ok) else sum(pb[[v]][ok], na.rm = TRUE))
  r[r$term != "(Intercept)", ] }))
IT[c("coef", "se", "t", "p")] <- lapply(IT[c("coef", "se", "t", "p")], round, 3)
write.csv(IT, file.path("output", "tables", "N_ag_innovation_tests.csv"), row.names = FALSE)
cat("\n=== (a1) CPU innovations (SD) on agricultural-event indicators, HC3 ===\n")
print(IT, row.names = FALSE)
cat(sprintf("\nMean innovation (SD): agricultural events %.2f, six intro decisions %.2f, other events %.2f, all other quarters %.2f\n",
            mean(pb$innov_sd[ok & pb$agA == 1]), mean(pb$innov_sd[ok & pb$intro == 1]),
            mean(pb$innov_sd[ok & pb$other == 1]), mean(pb$innov_sd[ok & pb$agA == 0 & pb$other == 0])))

pb$date <- pb$year + (pb$qtr - 0.5) / 4
pf <- pb[ok, ]
pf$mark <- factor(ifelse(pf$agU == 1, "Agricultural event, uncertainty-raising",
                  ifelse(pf$agR == 1, "Agricultural event, resolving",
                  ifelse(pf$other == 1, "Other climate-policy event", "Other quarter"))),
                  levels = c("Agricultural event, uncertainty-raising", "Agricultural event, resolving",
                             "Other climate-policy event", "Other quarter"))
g <- ggplot(pf, aes(date, innov_sd, fill = mark)) + geom_col(width = 0.22) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  scale_fill_manual(values = c("#d7301f", "#2b6cb0", "#9e9ac8", "grey75"), name = NULL) +
  scale_x_continuous(breaks = seq(2000, 2026, 2)) +
  labs(x = NULL, y = "CPU innovation (SD)") + theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")
ggsave(file.path("output", "figures", "fig_N_ag_innovations.png"), g, width = 9, height = 4, dpi = 300)

# ---- (a2) leave-one-agricultural-event-out ------------------------------------------------------
pooled_b <- function(s, data, exog = NULL)
  lp_pooled(data, s, "cpu", lagvars = c(ctrlB, s, "drought"), p = 5, hs = 2:5,
            cumulative = s %in% cum_vars, contemp = "drought", exog = exog, outcome_exog = "covid")
out_q <- function(qs) { d <- pb; d$ex <- ifelse(qid %in% qs, NA, 1); d }
aq <- ev[ev$agri == 1, ]
LO <- list(cbind(dropped = "none (baseline)", do.call(rbind, lapply(key, pooled_b, data = pb))))
for (i in seq_len(nrow(aq)))
  LO[[length(LO) + 1]] <- cbind(dropped = sprintf("%dQ%d", aq$year[i], aq$qtr[i]),
                                do.call(rbind, lapply(key, pooled_b, data = out_q(aq$year[i] * 10 + aq$qtr[i]), exog = "ex")))
LO[[length(LO) + 1]] <- cbind(dropped = "all agricultural quarters",
                              do.call(rbind, lapply(key, pooled_b, data = out_q(aq$year * 10 + aq$qtr), exog = "ex")))
LO <- do.call(rbind, LO)
LO[c("avg", "se", "t", "p")] <- lapply(LO[c("avg", "se", "t", "p")], round, 3)
write.csv(LO, file.path("output", "tables", "N_ag_leave_one_event_out.csv"), row.names = FALSE)
cat("\n=== (a2) Leave-one-agricultural-event-out, pooled h2-5 (baseline): average (t) ===\n")
LO$cell <- sprintf("%6.1f (%5.2f)", LO$avg, LO$t)
print(reshape(LO[, c("dropped", "outcome", "cell")], idvar = "dropped", timevar = "outcome", direction = "wide"), row.names = FALSE)

# ---- (b) agricultural events as the shock --------------------------------------------------------
outs_b <- c("cpu", key)
run_ev <- function(shock, covid, H = 12)
  setNames(lapply(outs_b, function(s)
    lp_la(pb, s, shock, lagvars = unique(c("cpu", ctrlB, s, "drought")), p = 5, H = H,
          cumulative = s %in% cum_vars, contemp = "drought",
          outcome_exog = if (covid) "covid" else NULL)), outs_b)
pool_ev <- function(shock, covid)
  do.call(rbind, lapply(outs_b, function(s)
    lp_pooled(pb, s, shock, lagvars = unique(c("cpu", ctrlB, s, "drought")), p = 5,
              hs = if (s == "cpu") 0:1 else 2:5, cumulative = s %in% cum_vars, contemp = "drought",
              outcome_exog = if (covid) "covid" else NULL)))
EV <- list(A_full = run_ev("agA", FALSE), A_base = run_ev("agA", TRUE),
           S_full = run_ev("agS", FALSE), S_base = run_ev("agS", TRUE))
PE <- rbind(cbind(shock = "Any ag event", version = "Full sample", pool_ev("agA", FALSE)),
            cbind(shock = "Any ag event", version = "Baseline (COVID dummy)", pool_ev("agA", TRUE)),
            cbind(shock = "Signed ag event (U=+1, R=-1)", version = "Full sample", pool_ev("agS", FALSE)),
            cbind(shock = "Signed ag event (U=+1, R=-1)", version = "Baseline (COVID dummy)", pool_ev("agS", TRUE)))
PE$horizons <- ifelse(PE$outcome == "cpu", "h0-1", "h2-5")
PE[c("avg", "se", "t", "p")] <- lapply(PE[c("avg", "se", "t", "p")], round, 3)
write.csv(PE, file.path("output", "tables", "N_ag_event_lp_pooled.csv"), row.names = FALSE)
cat("\n=== (b) Agricultural-event shock: pooled responses (CPU h0-1, outcomes h2-5) ===\n")
print(PE[, c("shock", "version", "outcome", "horizons", "avg", "se", "t", "p", "nobs")], row.names = FALSE)
cat("\n=== (b) Peak and significant horizons ===\n")
for (v in names(EV)) for (s in outs_b) { r <- EV[[v]][[s]]
  cat(sprintf("%-7s %-12s peak %7.2f at h%-2d sig90: %-12s sig68: %s\n", v, s, r$beta[which.max(abs(r$beta))],
              r$h[which.max(abs(r$beta))], paste(r$h[r$hi90 < 0 | r$lo90 > 0], collapse = ","),
              paste(r$h[r$hi68 < 0 | r$lo68 > 0], collapse = ","))) }
write.csv(do.call(rbind, lapply(names(EV), function(v) do.call(rbind, lapply(outs_b, function(s)
  cbind(spec = v, series = s, EV[[v]][[s]]))))), file.path("output", "tables", "N_ag_event_irfs.csv"), row.names = FALSE)

fig_ev <- function(pref, xlab, file, cap) {
  vers <- setNames(paste0(pref, c("_full", "_base")), c("Full sample, no COVID control", "Baseline: COVID dummy at outcome date"))
  pair <- function(s) {
    rs <- lapply(vers, function(v) EV[[v]][[s]])
    yl <- range(unlist(lapply(rs, function(r) c(r$lo90, r$hi90))))
    Map(function(r, nm) plot_irf(r, sprintf("%s\n%s", labs[s], nm)) + coord_cartesian(ylim = yl) + labs(x = xlab), rs, names(vers))
  }
  save_panel(unlist(lapply(outs_b, pair), recursive = FALSE), file.path("output", "figures", file),
             ncol = 2, width = 9, height = 15.5, caption = cap)
}
common <- paste("Lag-augmented LP, p = 5, HC3; lags of the event variable, CPU, EPU, world dairy prices, GDP, inflation,",
                "OCR and the outcome; drought current and lagged. Baseline adds the COVID dummy at the outcome date.",
                "Dark band 68%, light band 90%.")
fig_ev("A", "Quarters after an agricultural climate-policy event", "fig_N_ag_event_irfs_any.png",
       paste("Response to an agricultural climate-policy event quarter (0/1; 9 events).", common))
fig_ev("S", "Quarters after an uncertainty-raising agricultural event", "fig_N_ag_event_irfs_signed.png",
       paste("Response to a signed agricultural climate-policy event (+1 uncertainty-raising, 4 events; -1 resolving, 5 events).", common))
saveRDS(list(innov_test = IT, leave_one_out = LO, event_lp = EV, event_pooled = PE),
        file.path("output", "narrative_ag_results.rds"))
cat("\nAgricultural narrative checks done.\n")
