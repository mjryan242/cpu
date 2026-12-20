# 18_gdp_official.R
# Total GDP response using the official Stats NZ production-measure GDP (GDP_P.csv: chain-volume $m, actual,
# i.e. NOT seasonally adjusted), in place of the dissertation's GDP growth series (macro_data.xlsx).
#   Outcome: z_{t+h} = 100 (ln GDP_{t+h} - ln GDP_{t-1}); quarter-of-shock dummies absorb seasonality
#   (with z measured from t-1, the seasonal component at each h depends only on the quarter of t).
# Specifications (all baseline system otherwise: p = 5, HC3, drought contemp + lags, CPU first):
#   A  dissertation GDP series as outcome and control (Figure 3 as published)
#   B  official GDP as outcome; W keeps the dissertation GDP growth control
#   C  official GDP as outcome; W uses official GDP annual growth (y/y, seasonality-free) in place of the
#      dissertation series
# Each in the full sample (no COVID control) and the baseline (COVID dummy at the outcome date).

source(file.path("R", "lp_functions.R"))
source(file.path("R", "plot_functions.R"))
suppressMessages(library(sandwich))
pb <- read.csv(file.path("data", "panel_b.csv"))
go <- read.csv(file.path("..", "final", "GDP_P.csv"), check.names = FALSE)
names(go) <- c("q", "gdp_p_level")
go$gdp_p_level <- as.numeric(gsub(",", "", go$gdp_p_level))
go$quarter <- sub("Q", " Q", go$q)
go$gdp_p    <- c(NA, 100 * diff(log(go$gdp_p_level)))                 # q/q, NSA
go$gdp_p_yy <- c(rep(NA, 4), 100 * diff(log(go$gdp_p_level), 4))     # y/y, seasonality-free
pb <- merge(pb, go[, c("quarter", "gdp_p_level", "gdp_p", "gdp_p_yy")], by = "quarter", all.x = TRUE)
pb <- pb[order(pb$year, pb$qtr), ]
for (k in 2:4) pb[[paste0("q", k)]] <- as.numeric(pb$qtr == k)
seas  <- c("q2", "q3", "q4")
ctrlB <- c("epu", "dairy_w", "gdp", "infl", "ocr")
ctrlC <- c("epu", "dairy_w", "gdp_p_yy", "infl", "ocr")

est <- !is.na(pb$cpu) & !is.na(pb$gdp_p) & !is.na(pb$gdp)
sres <- resid(lm(gdp_p ~ factor(qtr), pb[est, ]))
cat(sprintf("q/q growth sd (2000Q1-2025Q4): dissertation series %.2f; official NSA %.2f; official net of quarter means %.2f\n",
            sd(pb$gdp[est]), sd(pb$gdp_p[est]), sd(sres)))
cat(sprintf("corr(dissertation q/q, official q/q net of quarter means) = %.3f\n", cor(pb$gdp[est], sres)))

versions <- c(`Full sample, no COVID control` = FALSE, `Baseline: COVID dummy at outcome date` = TRUE)
lp1 <- function(s, covid, ctrl, exog = NULL)
  lp_la(pb, s, "cpu", lagvars = c(ctrl, s, "drought"), p = 5, H = 12, cumulative = TRUE,
        contemp = "drought", exog = exog, outcome_exog = if (covid) "covid" else NULL)
pool1 <- function(s, covid, ctrl, exog = NULL, hs = 2:5)
  lp_pooled(pb, s, "cpu", lagvars = c(ctrl, s, "drought"), p = 5, hs = hs, cumulative = TRUE,
            contemp = "drought", exog = exog, outcome_exog = if (covid) "covid" else NULL)
specs <- list(
  `A dissertation GDP`                         = list(s = "gdp",   ctrl = ctrlB, exog = NULL),
  `B official GDP (NSA), dissertation GDP control` = list(s = "gdp_p", ctrl = ctrlB, exog = seas),
  `C official GDP (NSA), official y/y GDP control` = list(s = "gdp_p", ctrl = ctrlC, exog = seas))
R <- lapply(specs, function(sp) lapply(versions, function(cv) lp1(sp$s, cv, sp$ctrl, sp$exog)))

sig <- function(r) sprintf("h0 %5.2f (t %5.2f)  min %6.2f at h%-2d max %5.2f at h%-2d sig90: %-8s sig68: %s",
  r$beta[1], r$beta[1] / r$se[1], min(r$beta), r$h[which.min(r$beta)], max(r$beta), r$h[which.max(r$beta)],
  paste(r$h[r$hi90 < 0 | r$lo90 > 0], collapse = ","), paste(r$h[r$hi68 < 0 | r$lo68 > 0], collapse = ","))
cat("\n=== Total GDP response, h0-12 ===\n")
for (sp in names(R)) for (nm in names(versions)) cat(sprintf("%-48s %-38s %s\n", sp, nm, sig(R[[sp]][[nm]])))

P <- do.call(rbind, lapply(names(specs), function(sp) do.call(rbind, lapply(c(2, 6), function(h0)
  do.call(rbind, Map(function(cv, nm) cbind(spec = sp, version = nm, hs = sprintf("h%d-%d", h0, h0 + 3),
    pool1(specs[[sp]]$s, cv, specs[[sp]]$ctrl, specs[[sp]]$exog, hs = h0:(h0 + 3))), versions, names(versions)))))))
P[c("avg", "se", "t", "p")] <- lapply(P[c("avg", "se", "t", "p")], round, 3)
write.csv(P, file.path("output", "tables", "gdp_official_pooled.csv"), row.names = FALSE)
cat("\n=== Pooled ===\n"); print(P[, c("spec", "version", "hs", "avg", "se", "t", "p", "nobs")], row.names = FALSE)

tab <- do.call(rbind, lapply(names(R), function(sp) do.call(rbind, Map(function(r, nm)
  cbind(spec = sp, version = nm, r[, c("h", "beta", "se", "lo90", "hi90", "lo68", "hi68", "nobs")]), R[[sp]], names(versions)))))
num <- sapply(tab, is.numeric); tab[num] <- lapply(tab[num], round, 2)
write.csv(tab, file.path("output", "tables", "gdp_official_irfs.csv"), row.names = FALSE)

# ---- figure: rows = specifications, columns = full sample / baseline ----------------------------
rowlab <- c(`A dissertation GDP` = "Real GDP, dissertation series (% level)",
            `B official GDP (NSA), dissertation GDP control` = "Real GDP, official Stats NZ (% level)",
            `C official GDP (NSA), official y/y GDP control` = "Official GDP, official GDP control (% level)")
yl <- range(unlist(lapply(R, function(x) lapply(x, function(r) c(r$lo90, r$hi90)))))
pl <- unlist(lapply(names(R), function(sp) Map(function(r, nm) plot_irf(r, sprintf("%s\n%s", rowlab[sp], nm)) +
  coord_cartesian(ylim = yl), R[[sp]], names(versions))), recursive = FALSE)
suppressMessages(save_panel(pl, file.path("output", "figures", "fig_B_gdp_official.png"), ncol = 2, width = 9, height = 9.6,
  caption = paste("Per 1-SD of the CPU index; cumulative % change in the level. Official series: Stats NZ GDP(P), chain volume,",
                  "not seasonally adjusted; quarter dummies included. Baseline system; dark band 68%, light band 90%.")))
# paper version of the official-GDP row (no caption), for swapping into Figure 3 if adopted
suppressMessages(save_panel(Map(function(r, nm) plot_irf(r, sprintf("%s\n%s", rowlab[2], nm)) +
  coord_cartesian(ylim = range(unlist(lapply(R[[2]], function(r) c(r$lo90, r$hi90))))), R[[2]], names(versions)),
  file.path("output", "figures", "fig_B_gdp_official_row.png"), ncol = 2, width = 9, height = 3.4))
