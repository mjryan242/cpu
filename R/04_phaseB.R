# 04_phaseB.R
# Phase B: full agriculture system with EPU, world dairy prices, drought and a COVID control.
#
#   Baseline (B): lag-augmented LP, p = 5, HC3, h = 0..12
#     W (5 lags each) = [CPU, EPU, world dairy price growth, GDP growth, inflation, OCR, own]
#     Drought (ERA5 soil dryness): contemporaneous + 5 lags (exogenous weather).
#     COVID: outcome-date control -- the alert-level 3-4 lockdown dummy aligned with the outcome
#            (covid_{t+h} for levels; sum_{k=0..h} covid_{t+k} for cumulative outcomes), so the
#            regression nets out lockdown effects on the outcome without dropping observations.
#     CPU ordered first among the endogenous variables.
#   Outcomes: ANZ ag survey balances (levels); sector GDP, AFF and ag lending (cumulative % level).

source(file.path("R", "lp_functions.R"))
source(file.path("R", "plot_functions.R"))
suppressMessages(library(sandwich))
pb <- read.csv(file.path("data", "panel_b.csv"))

survey  <- c("ag_invint", "ag_activity", "ag_export", "ag_conf")
sector  <- c("gdp_ag", "gdp_foodbev", "gdp_forestry", "gdp_fish", "aff", "aglend")
outs    <- c(survey, sector)
key     <- c("ag_invint", "ag_activity", "ag_export", "gdp_ag")
cum_vars <- c(sector, "gdp", "inv")
labs <- c(ag_invint = "Ag investment intentions (net %)", ag_activity = "Ag own-activity expectations (net %)",
          ag_export = "Ag export intentions (net %)", ag_conf = "Ag business confidence (net %)",
          gdp_ag = "Agriculture GDP, cumulative (% level)", gdp_foodbev = "Food & beverage mfg GDP, cumulative (%)",
          gdp_forestry = "Forestry GDP, cumulative (%)", gdp_fish = "Fishing & AFF support GDP, cumulative (%)",
          aff = "AFF output (thesis series), cumulative (%)", aglend = "Ag lending, cumulative (% level)")

ctrlB <- c("epu", "dairy_w", "gdp", "infl", "ocr")

# covid_out: outcome-date COVID control(s); character(0) switches it off
run <- function(series, ctrl = ctrlB, drought = TRUE, data = pb, p = 5, H = 12,
                shock = "cpu", contemp_extra = NULL, covid_out = "covid", ...) {
  setNames(lapply(series, function(s)
    lp_la(data, s, shock, lagvars = c(ctrl, s, if (drought) "drought"), p = p, H = H,
          cumulative = s %in% cum_vars, contemp = unique(c(if (drought) "drought", contemp_extra)),
          outcome_exog = if (length(covid_out)) covid_out else NULL, ...)), series)
}
pooled <- function(series, ctrl = ctrlB, drought = TRUE, data = pb, p = 5, hs = 2:5,
                   contemp_extra = NULL, covid_out = "covid", ...) {
  do.call(rbind, lapply(series, function(s)
    lp_pooled(data, s, "cpu", lagvars = c(ctrl, s, if (drought) "drought"), p = p, hs = hs,
              cumulative = s %in% cum_vars, contemp = unique(c(if (drought) "drought", contemp_extra)),
              outcome_exog = if (length(covid_out)) covid_out else NULL, ...)))
}

# ---- baseline and control decomposition ---------------------------------------------
B          <- run(outs)
B_none     <- run(outs, ctrl = c("gdp", "infl", "ocr"), drought = FALSE, covid_out = character(0))  # Phase A system
B_noCOVID  <- run(outs, covid_out = character(0))                                # full sample, no COVID control
B_noEPU    <- run(outs, ctrl = setdiff(ctrlB, "epu"))
B_noDairy  <- run(outs, ctrl = setdiff(ctrlB, "dairy_w"))
B_noDrght  <- run(outs, drought = FALSE)

# ---- robustness (all on top of the baseline COVID control) ----------------------------
B_commAll  <- run(outs, ctrl = sub("dairy_w", "comm_w", ctrlB))
B_dairyNZD <- run(outs, ctrl = sub("dairy_w", "dairy_n", ctrlB))
B_last     <- run(outs, contemp_extra = ctrlB)                                   # CPU ordered last
B_last_noCOVID <- run(outs, contemp_extra = ctrlB, covid_out = character(0))     # CPU last, no COVID control
B_covidT   <- run(outs, exog = "covid")                                          # + COVID dummy at shock date
B_p4       <- run(outs, p = 4)
B_p6       <- run(outs, p = 6)
B_hc1      <- run(outs, vcov_type = "HC1")
B_h20      <- run(outs, H = 20)
pb_detr <- pb; est <- !is.na(pb$cpu); tt <- seq_len(sum(est))
pb_detr$cpu[est] <- as.numeric(scale(resid(lm(pb$cpu[est] ~ tt))))
B_detr     <- run(outs, data = pb_detr)

specs <- list(`B baseline` = B, `Full sample, no COVID control` = B_noCOVID, `No new controls (Phase A)` = B_none,
              `B no EPU` = B_noEPU, `B no dairy` = B_noDairy, `B no drought` = B_noDrght,
              `B all-commodity index` = B_commAll, `B NZD dairy` = B_dairyNZD, `B CPU ordered last` = B_last,
              `Full sample, no COVID control, CPU ordered last` = B_last_noCOVID,
              `B + COVID dummy at t` = B_covidT, `B p=4` = B_p4, `B p=6` = B_p6, `B HC1` = B_hc1,
              `B detrended CPU` = B_detr)

summary_tab <- do.call(rbind, lapply(names(specs), function(sp) do.call(rbind, lapply(outs, function(o)
  cbind(spec = sp, series = o, sig_summary(specs[[sp]][[o]], 0:6))))))
num <- sapply(summary_tab, is.numeric); summary_tab[num] <- lapply(summary_tab[num], round, 2)
write.csv(summary_tab, file.path("output", "tables", "B_summary.csv"), row.names = FALSE)
write.csv(do.call(rbind, lapply(names(specs), function(sp) do.call(rbind, lapply(outs, function(o)
  cbind(spec = sp, series = o, specs[[sp]][[o]]))))), file.path("output", "tables", "B_irfs_all.csv"), row.names = FALSE)
options(width = 230)
cat("\n=== Summary, h = 0..6 (key outcomes) ===\n")
print(summary_tab[summary_tab$series %in% c(key, "ag_conf"),
                  c("spec", "series", "min_beta", "h_at_min", "sig90_h", "min_nobs", "max_k")], row.names = FALSE)

# ---- pooled average response h = 2..5 ------------------------------------------------
P <- rbind(cbind(spec = "B baseline", pooled(outs)),
           cbind(spec = "Full sample, no COVID control", pooled(outs, covid_out = character(0))),
           cbind(spec = "No new controls (Phase A)", pooled(outs, ctrl = c("gdp", "infl", "ocr"), drought = FALSE, covid_out = character(0))),
           cbind(spec = "B CPU ordered last", pooled(outs, contemp_extra = ctrlB)),
           cbind(spec = "Full sample, no COVID control, CPU ordered last", pooled(outs, contemp_extra = ctrlB, covid_out = character(0))),
           cbind(spec = "B detrended CPU", pooled(outs, data = pb_detr)),
           cbind(spec = "B all-commodity", pooled(outs, ctrl = sub("dairy_w", "comm_w", ctrlB))),
           cbind(spec = "B NZD dairy", pooled(outs, ctrl = sub("dairy_w", "dairy_n", ctrlB))),
           cbind(spec = "B p=4", pooled(outs, p = 4)),
           cbind(spec = "B p=6", pooled(outs, p = 6)))
P[c("avg", "se", "t", "p")] <- lapply(P[c("avg", "se", "t", "p")], round, 3)
write.csv(P, file.path("output", "tables", "B_pooled_h2_5.csv"), row.names = FALSE)
cat("\n=== Pooled average response, h = 2..5 (key outcomes) ===\n")
print(P[P$outcome %in% c(key, "ag_conf", "aff"), ], row.names = FALSE)
cat("\n=== Pooled, baseline, all outcomes ===\n"); print(P[P$spec == "B baseline", ], row.names = FALSE)

# ---- shock size: CPU innovation SD in the B system -------------------------------------
Xi <- data.frame(cpu = pb$cpu, drought_t = pb$drought)
for (v in c("cpu", ctrlB, "drought")) for (l in 1:5) Xi[[paste0(v, "_L", l)]] <- shift_vec(pb[[v]], l)
Xi <- Xi[complete.cases(Xi), ]
fit_cpu <- lm(cpu ~ ., Xi); innov_sd <- sd(resid(fit_cpu))
cat(sprintf("\nCPU innovation SD (B system) = %.3f\n", innov_sd))
writeLines(sprintf("%.6f", innov_sd), file.path("output", "tables", "B_cpu_innovation_sd.txt"))

# ---- does weather / dairy / EPU predict CPU? (HC3 Wald tests on blocks of lags) --------
wald <- function(fit, pat) {
  nm <- grep(pat, names(coef(fit)), value = TRUE); b <- coef(fit)[nm]; V <- vcovHC(fit, type = "HC3")[nm, nm]
  W <- as.numeric(t(b) %*% solve(V) %*% b); data.frame(block = pat, df = length(nm), wald = round(W, 2),
                                                        p = round(pchisq(W, length(nm), lower.tail = FALSE), 3))
}
WT <- rbind(wald(fit_cpu, "^drought"), wald(fit_cpu, "^dairy_w_L"), wald(fit_cpu, "^epu_L"),
            wald(fit_cpu, "^gdp_L"), wald(fit_cpu, "^ocr_L"))
cat("\n=== Predictors of CPU_t (given CPU lags): HC3 Wald tests ===\n"); print(WT, row.names = FALSE)
write.csv(WT, file.path("output", "tables", "B_cpu_predictability.csv"), row.names = FALSE)

# ---- sanity check: drought shock (drought ordered first; exogenous weather) ------------
D <- setNames(lapply(c("gdp_ag", "gdp_foodbev", "ag_activity", "ag_invint"), function(s)
  lp_la(pb, s, "drought", lagvars = c("cpu", ctrlB, s), p = 5, H = 12, cumulative = s %in% cum_vars,
        outcome_exog = "covid")), c("gdp_ag", "gdp_foodbev", "ag_activity", "ag_invint"))
cat("\n=== Sanity: response to a 1-SD drought shock (h0-6 beta) ===\n")
for (s in names(D)) cat(sprintf("%-12s %s\n", s, paste(sprintf("%6.2f", D[[s]]$beta[1:7]), collapse = "")))

# ---- figures -----------------------------------------------------------------------------
scale_res <- function(r, k) { cols <- c("beta", "lo90", "hi90", "lo68", "hi68", "se"); r[cols] <- r[cols] * k; r }
figdir <- file.path("output", "figures")
ctl_txt <- "controls: EPU, world dairy prices, GDP, inflation, OCR, drought; COVID lockdown control at the outcome date"
save_panel(lapply(survey, function(n) plot_irf(scale_res(B[[n]], innov_sd), labs[n])),
           file.path(figdir, "fig_B_survey_headline.png"), height = 6.5,
           caption = sprintf("Response to a 1-SD CPU innovation (= %.2f SD of the index). Lag-augmented LP, p = 5, HC3; %s. Bands 90%%/68%%.", innov_sd, ctl_txt))
save_panel(lapply(sector, function(n) plot_irf(scale_res(B[[n]], innov_sd), labs[n])),
           file.path(figdir, "fig_B_sector_headline.png"), height = 9.5,
           caption = sprintf("Response to a 1-SD CPU innovation (= %.2f SD of the index). Cumulative %% change in level; %s. Bands 90%%/68%%.", innov_sd, ctl_txt))
save_panel(lapply(key, function(n) plot_irf_compare(list(`No new controls (Phase A)` = B_none[[n]], `Full sample, no COVID control` = B_noCOVID[[n]],
                                                         `Baseline: + COVID outcome control` = B[[n]]), labs[n])),
           file.path(figdir, "fig_B_control_decomposition.png"), height = 7.5,
           caption = "What the controls do. Per 1-SD of the CPU index level. 90% bands.")
save_panel(lapply(key, function(n) plot_irf_compare(list(`Baseline` = B[[n]], `CPU ordered last` = B_last[[n]],
                                                         `Detrended CPU` = B_detr[[n]], `All-commodity index` = B_commAll[[n]],
                                                         `NZD dairy` = B_dairyNZD[[n]]), labs[n])),
           file.path(figdir, "fig_B_robustness.png"), height = 7.5,
           caption = "Robustness of the baseline. Per 1-SD of the CPU index level. 90% bands.")
save_panel(lapply(outs, function(n) plot_irf(B_h20[[n]], labs[n])), file.path(figdir, "figA_B_h20.png"),
           height = 15, caption = "Appendix: baseline to h = 20 (per 1-SD of index level).")
save_panel(lapply(names(D), function(n) plot_irf(D[[n]], labs[n])), file.path(figdir, "figA_drought_sanity.png"),
           height = 6.5, caption = "Sanity check: response to a 1-SD drought (soil dryness) shock, drought ordered first.")

saveRDS(c(specs, list(B_h20 = B_h20, drought_shock = D, innov_sd = innov_sd)), file.path("output", "phaseB_results.rds"))
cat("\nPhase B done.\n")
