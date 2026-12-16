# 03_gating.R
# Phase A gating results on Sophie's existing data: do the agricultural responses survive
# lag-augmented LPs (p = 5, EHW/HC3 errors) at 90%?
#
# Specs
#   S0  thesis spec (4 lags, HC3, h=1..20) -- from 02_replicate.R
#   S1  thesis control set, p = 5, h = 0..12, CPI-level bug fixed, cumulative for growth vars
#   S2  interim ag-focused system: W = [cpu, gdp, infl, ocr, y], p = 5, h = 0..12
#       (EPU, commodity prices and drought are added in Phase B once supplied)
#   S2-HC1 / S2-h20 / S2-p4 / S2-p6 / S2-covid  quick sensitivity checks

source(file.path("R", "lp_functions.R"))
source(file.path("R", "plot_functions.R"))
panel <- read.csv(file.path("data", "panel.csv"))
orig  <- readRDS(file.path("output", "replication_results.rds"))

ag_series <- c("ag_conf", "ag_activity", "ag_invint", "ag_export", "aff", "aglend")
cum_vars  <- c("aff", "aglend", "inv", "gdp")              # growth rates -> cumulative
labs <- c(ag_conf = "Ag business confidence (net %)", ag_activity = "Ag own-activity expectations (net %)",
          ag_invint = "Ag investment intentions (net %)", ag_export = "Ag export intentions (net %)",
          aff = "AFF output, cumulative (% level)", aglend = "Ag lending, cumulative (% level)",
          inv = "Private investment, cumulative (% level)", gdp = "Real GDP, cumulative (% level)")

thesis_ctrl <- c("inv", "gdp", "infl", "unemp", "ocr")       # inflation, not CPI level
interim_ctrl <- c("gdp", "infl", "ocr")

run <- function(series, ctrl, p = 5, H = 12, ...) {
  setNames(lapply(series, function(s)
    lp_la(panel, s, "cpu", lagvars = c(ctrl, s), p = p, H = H,
          cumulative = s %in% cum_vars, ...)), series)
}

S1      <- run(c(ag_series, "inv", "gdp"), thesis_ctrl)
S2      <- run(ag_series, interim_ctrl)
S2_hc1  <- run(ag_series, interim_ctrl, vcov_type = "HC1")
S2_h20  <- run(ag_series, interim_ctrl, H = 20)
S2_p4   <- run(ag_series, interim_ctrl, p = 4)
S2_p6   <- run(ag_series, interim_ctrl, p = 6)
S2_cov  <- run(ag_series, interim_ctrl, exog = "covid")

# CPU ordered last: contemporaneous macro controls (GDP, inflation, OCR) at t
S2_last <- run(ag_series, interim_ctrl, contemp = interim_ctrl)

# linearly detrended CPU (re-standardised to SD 1); index trends up over 2000-2025
panel_raw <- panel
tt <- seq_len(nrow(panel))
panel$cpu <- as.numeric(scale(resid(lm(panel_raw$cpu ~ tt))))
S2_detr <- run(ag_series, interim_ctrl)
panel <- panel_raw

# pre-COVID sample (estimation data end 2019Q4, so leads never enter 2020+)
panel <- panel_raw[panel_raw$year <= 2019, ]
S2_pre <- run(ag_series, interim_ctrl)
panel <- panel_raw

# Pooled test: average response over h = 2..5 in one regression per series (avoids
# horizon-by-horizon multiple testing). Dependent = mean_{k=2..5} z_{t+k}.
pooled <- do.call(rbind, lapply(ag_series, function(s) {
  y <- panel[[s]]
  if (s %in% cum_vars) {
    cz <- function(h) Reduce(`+`, lapply(0:h, function(k) shift_vec(y, -k)))
    z <- Reduce(`+`, lapply(2:5, cz)) / 4
  } else z <- Reduce(`+`, lapply(2:5, function(k) shift_vec(y, -k))) / 4
  d <- panel
  # same regressors as lp_la (shock_t + 5 lags of cpu, own series, controls); built by hand
  # because the dependent variable is a multi-horizon average, not a single series
  local({
    X <- data.frame(z = z, shock_t = d$cpu)
    for (v in unique(c("cpu", s, interim_ctrl))) for (l in 1:5) X[[paste0(v, "_L", l)]] <- shift_vec(d[[v]], l)
    X <- X[complete.cases(X), ]; f <- lm(z ~ ., X); V <- sandwich::vcovHC(f, type = "HC3")
    b <- coef(f)["shock_t"]; se <- sqrt(V["shock_t", "shock_t"])
    data.frame(series = s, avg_h2_5 = b, se = se, t = b / se, p = 2 * pnorm(-abs(b / se)), nobs = nrow(X))
  })
}))
pooled[-1] <- lapply(pooled[-1], function(x) round(x, 3))
cat("\nPooled average response h = 2..5 (S2 system, HC3):\n"); print(pooled, row.names = FALSE)
write.csv(pooled, file.path("output", "tables", "pooled_h2_5.csv"), row.names = FALSE)

# Size of a typical CPU innovation: residual SD of CPU_t on 5 lags of the S2 system.
Xi <- data.frame(cpu = panel$cpu)
for (v in c("cpu", interim_ctrl)) for (l in 1:5) Xi[[paste0(v, "_L", l)]] <- shift_vec(panel[[v]], l)
Xi <- Xi[complete.cases(Xi), ]
innov_sd <- sd(resid(lm(cpu ~ ., Xi)))
cat(sprintf("\nCPU innovation SD = %.3f (index-level SD = 1). Multiply IRFs by %.3f to express per 1-SD innovation.\n",
            innov_sd, innov_sd))
writeLines(sprintf("%.6f", innov_sd), file.path("output", "tables", "cpu_innovation_sd.txt"))

# CPI-level bug: thesis spec for confidence with CPI level vs inflation (4 lags, HC3)
conf_fixed <- lp_sophie(panel, "ag_conf", c("ag_conf", "inv", "gdp", "infl", "unemp", "ocr"))

# ---- summary tables -------------------------------------------------------------------
summ <- function(res_list, spec, hs = 0:6) {
  do.call(rbind, lapply(names(res_list), function(n)
    cbind(spec = spec, series = n, sig_summary(res_list[[n]], hs))))
}
summary_tab <- rbind(
  summ(orig[ag_series], "S0 thesis (p=4, h1-20)", hs = 1:6),
  summ(S1, "S1 thesis ctrl, p=5"),
  summ(S2, "S2 interim ag system, p=5"),
  summ(S2_hc1, "S2 HC1"),
  summ(S2_p4, "S2 p=4"),
  summ(S2_p6, "S2 p=6"),
  summ(S2_cov, "S2 + COVID dummy"),
  summ(S2_last, "S2 CPU ordered last"),
  summ(S2_detr, "S2 detrended CPU"),
  summ(S2_pre, "S2 pre-COVID (2000-2019)")
)
num <- sapply(summary_tab, is.numeric); summary_tab[num] <- lapply(summary_tab[num], round, 2)
write.csv(summary_tab, file.path("output", "tables", "gating_summary.csv"), row.names = FALSE)
options(width = 220)
print(summary_tab, row.names = FALSE)

long <- function(res_list, spec) do.call(rbind, Map(function(r, n) cbind(spec = spec, series = n, r), res_list, names(res_list)))
write.csv(rbind(long(S1, "S1"), long(S2, "S2"), long(S2_hc1, "S2_HC1"), long(S2_h20, "S2_h20"),
                long(S2_p4, "S2_p4"), long(S2_p6, "S2_p6"), long(S2_cov, "S2_covid"),
                long(S2_last, "S2_cpu_last"), long(S2_detr, "S2_detrended"), long(S2_pre, "S2_precovid")),
          file.path("output", "tables", "gating_irfs_all.csv"), row.names = FALSE)

cat("\nCPI-level bug, confidence (thesis spec, h1-8):\n")
print(round(rbind(cpi_level = orig$ag_conf$beta[1:8], inflation = conf_fixed$beta[1:8],
                  se_cpi_level = orig$ag_conf$se[1:8], se_inflation = conf_fixed$se[1:8]), 2))

cat("\nS2 detail (h0-8): beta, lo90, hi90\n")
for (s in ag_series) {
  r <- S2[[s]][S2[[s]]$h <= 8, ]
  cat(sprintf("%-12s beta: %s\n             lo90: %s\n             hi90: %s\n", s,
              paste(sprintf("%7.2f", r$beta), collapse = ""), paste(sprintf("%7.2f", r$lo90), collapse = ""),
              paste(sprintf("%7.2f", r$hi90), collapse = "")))
}

# ---- figures --------------------------------------------------------------------------
fig <- function(res_list, file, cap, height = 9.5) {
  save_panel(lapply(names(res_list), function(n) plot_irf(res_list[[n]], labs[n])),
             file.path("output", "figures", file), ncol = 2, height = height, caption = cap)
}
fig(S2, "fig_S2_interim_ag_system.png",
    "Lag-augmented LP, p = 5, W = [CPU, GDP growth, inflation, OCR, own], HC3. Bands: 90% (light), 68% (dark).")
fig(S1[ag_series], "fig_S1_thesis_controls_p5.png",
    "Lag-augmented LP, p = 5, thesis control set (inflation replaces CPI level), HC3. Bands: 90%, 68%.")
fig(S1[c("inv", "gdp")], "fig_S1_macro_benchmark.png",
    "Macro benchmark: lag-augmented LP, p = 5, thesis control set, HC3. Bands: 90%, 68%.", height = 3.6)
fig(S2_h20, "figA_S2_h20.png", "Appendix: S2 to h = 20.")
save_panel(lapply(ag_series, function(n)
  plot_irf_compare(list(`Thesis (p=4, HC3)` = orig[[n]][orig[[n]]$h <= 12, ],
                        `S1 thesis ctrl p=5` = S1[[n]], `S2 interim p=5` = S2[[n]]), labs[n])),
  file.path("output", "figures", "fig_compare_specs.png"), ncol = 2, height = 10.5,
  caption = "90% bands. AFF and lending: thesis = quarterly growth; S1/S2 = cumulative level response, so scales differ.")
save_panel(lapply(ag_series, function(n)
  plot_irf_compare(list(`S2 baseline` = S2[[n]], `CPU ordered last` = S2_last[[n]],
                        `Detrended CPU` = S2_detr[[n]], `Pre-COVID` = S2_pre[[n]]), labs[n])),
  file.path("output", "figures", "fig_S2_robustness.png"), ncol = 2, height = 10.5,
  caption = "Interim ag system (p = 5, HC3) under alternative identification / sample. 90% bands.")
saveRDS(list(S1 = S1, S2 = S2, S2_hc1 = S2_hc1, S2_h20 = S2_h20, S2_p4 = S2_p4, S2_p6 = S2_p6,
             S2_cov = S2_cov, S2_last = S2_last, S2_detr = S2_detr, S2_pre = S2_pre,
             conf_fixed = conf_fixed), file.path("output", "gating_results.rds"))
