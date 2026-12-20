# 07_narrative.R
# Narrative identification checks, using the dated event list in data/narrative_events.csv.
#
# Classification rule (fixed before estimation):
#   U (uncertainty-raising): a government action, change of government or international agreement
#     that introduces new prospective obligations or opens existing climate-policy settings
#     (especially for agriculture) to revision.
#   R (resolving): a decision that removes or defers an agricultural obligation, or closes a review.
#   Opposition statements are excluded. Timing is set by the legislative calendar, elections or
#   international meetings, not by current farm conditions.
#
# (a) Does the index track the events?
#     - CPU innovations (CPU_t net of 5 lags of CPU, EPU, dairy, GDP, inflation, OCR and drought,
#       plus current drought) in event quarters vs drought, dairy-collapse and GFC quarters.
#     - Leave-one-event-out: the observation for each U quarter excluded in turn (equivalent to a
#       shock-date dummy), then all U quarters together; pooled h = 2..5 baseline estimates.
# (b) Event dummies as the shock: lag-augmented LP with U_t (and signed U_t - R_t) in place of
#     CPU, controlling for lagged CPU and the baseline controls; full sample and COVID-dummy baseline.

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

# ---- event and comparison indicators ---------------------------------------------------
qid <- pb$year * 10 + pb$qtr
pb$evU <- as.numeric(qid %in% (ev$year * 10 + ev$qtr)[ev$type == "U"])
pb$evR <- as.numeric(qid %in% (ev$year * 10 + ev$qtr)[ev$type == "R"])
pb$evS <- pb$evU - pb$evR
est <- !is.na(pb$cpu)                       # estimation rows (CPU available)
pb[!est, c("evU", "evR", "evS")] <- NA

# drought episodes (RBNZ AN2026/08 Fig. 3 bars, Dec-Feb): mark the Q4 and following Q1
de <- read.csv(file.path("data", "raw_new", "drought_episodes_RBNZ_AN2026_fig3.csv"))
dq <- unlist(lapply(as.integer(substr(de$bar_start, 1, 4)), function(y) c(y * 10 + 4, (y + 1) * 10 + 1)))
pb$drought_ep <- as.numeric(qid %in% dq)
# dairy-price collapses: bottom decile of world dairy price growth (estimation sample)
thr <- quantile(pb$dairy_w[est], 0.10, na.rm = TRUE)
pb$dairy_crash <- as.numeric(!is.na(pb$dairy_w) & pb$dairy_w <= thr)
pb$gfc <- as.numeric(qid %in% c(20084, 20091))

# ---- (a1) CPU innovations ----------------------------------------------------------------
Xi <- data.frame(cpu = pb$cpu, drought_t = pb$drought)
for (v in c("cpu", ctrlB, "drought")) for (l in 1:5) Xi[[paste0(v, "_L", l)]] <- shift_vec(pb[[v]], l)
ok <- complete.cases(Xi)
fit_cpu <- lm(cpu ~ ., Xi[ok, ])
pb$innov <- NA; pb$innov[ok] <- resid(fit_cpu)
s_innov <- sd(pb$innov, na.rm = TRUE)
pb$innov_sd <- pb$innov / s_innov           # innovations in SD units

it <- lm(innov_sd ~ evU + evR + drought_ep + dairy_crash + gfc, data = pb)
V  <- vcovHC(it, type = "HC3")
IT <- data.frame(term = names(coef(it)), coef = coef(it), se = sqrt(diag(V)))
IT$t <- IT$coef / IT$se; IT$p <- 2 * pnorm(-abs(IT$t))
IT$n_quarters <- c(sum(ok), sapply(c("evU", "evR", "drought_ep", "dairy_crash", "gfc"), function(v) sum(pb[[v]][ok], na.rm = TRUE)))
IT[c("coef", "se", "t", "p")] <- lapply(IT[c("coef", "se", "t", "p")], round, 3)
write.csv(IT, file.path("output", "tables", "N_innovation_tests.csv"), row.names = FALSE)
cat("\n=== (a1) CPU innovations (SD units) on event and comparison indicators, HC3 ===\n")
print(IT, row.names = FALSE)

# rank of event-quarter innovations
pb$rank <- NA; pb$rank[ok] <- rank(-pb$innov[ok])
evtab <- merge(ev, data.frame(year = pb$year, qtr = pb$qtr, innov_sd = round(pb$innov_sd, 2),
                              rank_of = paste0(pb$rank, "/", sum(ok))), by = c("year", "qtr"), all.x = TRUE)
evtab <- evtab[order(evtab$year, evtab$qtr), c("year", "qtr", "type", "innov_sd", "rank_of", "event")]
write.csv(evtab, file.path("output", "tables", "N_event_innovations.csv"), row.names = FALSE)
cat("\n=== Innovation in each event quarter (rank 1 = largest positive) ===\n")
print(evtab[, 1:5], row.names = FALSE)

# figure: innovations with event and comparison quarters marked
pb$date <- pb$year + (pb$qtr - 0.5) / 4
pf <- pb[ok, ]
pf$mark <- ifelse(pf$evU == 1, "Uncertainty-raising event", ifelse(pf$evR == 1, "Resolving event",
           ifelse(pf$drought_ep == 1 | pf$dairy_crash == 1 | pf$gfc == 1, "Drought / dairy collapse / GFC", "Other quarter")))
pf$mark <- factor(pf$mark, levels = c("Uncertainty-raising event", "Resolving event", "Drought / dairy collapse / GFC", "Other quarter"))
g <- ggplot(pf, aes(date, innov_sd, fill = mark)) + geom_col(width = 0.22) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  scale_fill_manual(values = c("#d7301f", "#2b6cb0", "#e6a100", "grey70"), name = NULL) +
  scale_x_continuous(breaks = seq(2000, 2026, 2)) +
  labs(x = NULL, y = "CPU innovation (SD)") + theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")
ggsave(file.path("output", "figures", "fig_N_innovations.png"), g, width = 9, height = 4, dpi = 300)

# ---- (a2) leave-one-event-out (dummy out each U quarter at the shock date) --------------------
pooled_b <- function(s, data, exog = NULL, covid = TRUE)
  lp_pooled(data, s, "cpu", lagvars = c(ctrlB, s, "drought"), p = 5, hs = 2:5,
            cumulative = s %in% cum_vars, contemp = "drought", exog = exog,
            outcome_exog = if (covid) "covid" else NULL)
uq <- ev[ev$type == "U", ]
# A dummy for a single quarter fits that observation exactly (leverage 1), so HC3 is undefined.
# Excluding the observation is numerically identical for the point estimate and keeps HC3
# well defined: the exclusion enters as an exogenous column that is NA in the event quarter(s).
out_q <- function(qs) { d <- pb; d$ex <- ifelse((d$year * 10 + d$qtr) %in% qs, NA, 1); d }
LO <- list(cbind(dropped = "none (baseline)", do.call(rbind, lapply(key, pooled_b, data = pb))))
for (i in seq_len(nrow(uq)))
  LO[[length(LO) + 1]] <- cbind(dropped = sprintf("%dQ%d", uq$year[i], uq$qtr[i]),
                                do.call(rbind, lapply(key, pooled_b, data = out_q(uq$year[i] * 10 + uq$qtr[i]), exog = "ex")))
LO[[length(LO) + 1]] <- cbind(dropped = "all U quarters",
                              do.call(rbind, lapply(key, pooled_b, data = out_q(uq$year * 10 + uq$qtr), exog = "ex")))
LO <- do.call(rbind, LO)
LO[c("avg", "se", "t", "p")] <- lapply(LO[c("avg", "se", "t", "p")], round, 3)
write.csv(LO, file.path("output", "tables", "N_leave_one_event_out.csv"), row.names = FALSE)
cat("\n=== (a2) Leave-one-event-out, pooled h2-5 (baseline with COVID dummy): t-stats ===\n")
print(reshape(LO[, c("dropped", "outcome", "t")], idvar = "dropped", timevar = "outcome", direction = "wide"), row.names = FALSE)
cat("--- averages ---\n")
print(reshape(LO[, c("dropped", "outcome", "avg")], idvar = "dropped", timevar = "outcome", direction = "wide"), row.names = FALSE)

# ---- (b) event dummies as the shock ------------------------------------------------------------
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
EV <- list(U_full = run_ev("evU", FALSE), U_base = run_ev("evU", TRUE),
           S_full = run_ev("evS", FALSE), S_base = run_ev("evS", TRUE))
PE <- rbind(cbind(shock = "U events", version = "Full sample, no COVID control", pool_ev("evU", FALSE)),
            cbind(shock = "U events", version = "Baseline: COVID dummy", pool_ev("evU", TRUE)),
            cbind(shock = "Signed (U - R)", version = "Full sample, no COVID control", pool_ev("evS", FALSE)),
            cbind(shock = "Signed (U - R)", version = "Baseline: COVID dummy", pool_ev("evS", TRUE)))
PE$horizons <- ifelse(PE$outcome == "cpu", "h0-1", "h2-5")
PE[c("avg", "se", "t", "p")] <- lapply(PE[c("avg", "se", "t", "p")], round, 3)
write.csv(PE, file.path("output", "tables", "N_event_lp_pooled.csv"), row.names = FALSE)
cat("\n=== (b) Event-dummy shock: pooled responses (CPU over h0-1, outcomes over h2-5) ===\n")
print(PE[, c("shock", "version", "outcome", "horizons", "avg", "se", "t", "p", "nobs")], row.names = FALSE)
cat("\n=== (b) Horizons significant (U events) ===\n")
for (v in c("U_full", "U_base")) for (s in outs_b) { r <- EV[[v]][[s]]
  cat(sprintf("%-7s %-12s peak %7.2f at h%-2d sig90: %-14s sig68: %s\n", v, s, r$beta[which.max(abs(r$beta))],
              r$h[which.max(abs(r$beta))], paste(r$h[r$hi90 < 0 | r$lo90 > 0], collapse = ","),
              paste(r$h[r$hi68 < 0 | r$lo68 > 0], collapse = ","))) }
write.csv(do.call(rbind, lapply(names(EV), function(v) do.call(rbind, lapply(outs_b, function(s)
  cbind(spec = v, series = s, EV[[v]][[s]]))))), file.path("output", "tables", "N_event_irfs.csv"), row.names = FALSE)

# figure: U-event shock, full sample vs baseline, nested bands
vers <- c(`Full sample, no COVID control` = "U_full", `Baseline: COVID dummy at outcome date` = "U_base")
pair <- function(s) {
  rs <- lapply(vers, function(v) EV[[v]][[s]])
  yl <- range(unlist(lapply(rs, function(r) c(r$lo90, r$hi90))))
  Map(function(r, nm) plot_irf(r, sprintf("%s\n%s", labs[s], nm)) + coord_cartesian(ylim = yl) +
        labs(x = "Quarters after an uncertainty-raising policy event"), rs, names(vers))
}
save_panel(unlist(lapply(outs_b, pair), recursive = FALSE), file.path("output", "figures", "fig_N_event_irfs.png"),
           ncol = 2, width = 9, height = 15.5,
           caption = paste("Response to an uncertainty-raising climate-policy event quarter (narrative dummy, 9 events).",
                           "Lag-augmented LP, p = 5, HC3; lags of the event dummy, CPU, EPU, world dairy prices, GDP, inflation, OCR",
                           "and the outcome; drought current and lagged. Baseline adds the COVID dummy at the outcome date.",
                           "Dark band 68%, light band 90%."))
saveRDS(list(events = ev, innov_test = IT, leave_one_out = LO, event_lp = EV, event_pooled = PE),
        file.path("output", "narrative_results.rds"))
cat("\nNarrative checks done.\n")
