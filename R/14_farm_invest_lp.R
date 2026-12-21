# 14_farm_invest_lp.R
# Baseline LPs (h = 0..12) for measures of actual farm investment / input use built in 13_build_farm_invest.R:
#   fb_val   farm building consents, value of new + altered, real (deflated by CPI)
#   fb_floor floor area of new farm buildings (a volume measure; no deflation)
#   fb_n     number of new farm building consents
#   trac     tractor imports, CIF, real (OECD + ASEAN + GCC)
#   fert     fertiliser imports, CIF, real (APEC + EU + GCC)
# The import series in the paper are built in 21_farm_machinery.R and 22_fertiliser.R; trac and fert here are the earlier versions.
# Outcomes enter as cumulative quarterly log growth x 100, i.e. the response is the % change in the level.
# The series are not seasonally adjusted, so quarter-of-shock dummies enter as exogenous regressors: with
# z = log y_{t+h} - log y_{t-1}, the seasonal component depends only on the quarter of t for given h.
# CPI is only available to 2025Q4, so real growth ends there.
# System as in the baseline: W = [CPU, EPU, dairy, GDP, inflation, OCR, own], 5 lags; drought contemp +
# lags; CPU ordered first. Full sample and baseline (COVID dummy at the outcome date).

source(file.path("R", "lp_functions.R"))
source(file.path("R", "plot_functions.R"))
suppressMessages(library(sandwich))
pb <- read.csv(file.path("data", "panel_b.csv"))
fi <- read.csv(file.path("data", "farm_invest.csv"))
pq <- pb$quarter
pb <- merge(pb, fi, by = "quarter", all = TRUE)        # keep pre-2000 quarters so growth in 2000 Q1 is defined
pb <- pb[order(pb$quarter), ]

g    <- function(x) c(NA, 100 * diff(log(x)))
roll4 <- function(x) as.numeric(stats::filter(x, rep(1, 4), sides = 1))
real <- function(x) g(x) - pb$infl                     # infl = quarterly % change in CPI
pb$fb_val   <- real(pb$fb_val_tot)
pb$fb_floor <- g(pb$fb_floor_new)
pb$fb_n     <- g(pb$fb_n_new)
pb$trac     <- real(pb$trac_cif)
pb$fert     <- real(pb$fert_cif)
# robustness versions
pb$trac_alt <- real(pb$trac_cif_alt);  pb$fert_alt <- real(pb$fert_cif_alt)
pb$fb_val_nom <- g(pb$fb_val_tot);     pb$trac_nom <- g(pb$trac_cif); pb$fert_nom <- g(pb$fert_cif)
pb$fb_val_s4 <- g(roll4(pb$fb_val_tot)) - pb$infl      # growth of 4-quarter moving sums (smooths lumpiness)
pb$trac_s4   <- g(roll4(pb$trac_cif)) - pb$infl
pb$fert_s4   <- g(roll4(pb$fert_cif)) - pb$infl
pb <- pb[pb$quarter %in% pq, ]                         # back to the panel quarters
for (k in 2:4) pb[[paste0("q", k)]] <- as.numeric(pb$qtr == k)
seas <- c("q2", "q3", "q4")

outs <- c("fb_val", "fb_floor", "fb_n", "trac", "fert")
labs <- c(fb_val = "Farm building consents, real value (% level)",
          fb_floor = "Farm building consents, floor area (% level)",
          fb_n = "Farm building consents, number (% level)",
          trac = "Tractor imports, real (% level)", fert = "Fertiliser imports, real (% level)")
ctrlB <- c("epu", "dairy_w", "gdp", "infl", "ocr")
run1 <- function(s, covid = TRUE, contemp_extra = NULL, H = 12)
  lp_la(pb, s, "cpu", lagvars = c(ctrlB, s, "drought"), p = 5, H = H, cumulative = TRUE,
        contemp = unique(c("drought", contemp_extra)), exog = seas, outcome_exog = if (covid) "covid" else NULL)
pool1 <- function(s, covid = TRUE, contemp_extra = NULL, exog = seas, hs = 2:5)
  lp_pooled(pb, s, "cpu", lagvars = c(ctrlB, s, "drought"), p = 5, hs = hs, cumulative = TRUE,
            contemp = unique(c("drought", contemp_extra)), exog = exog, outcome_exog = if (covid) "covid" else NULL)

versions <- c(`Full sample, no COVID control` = FALSE, `Baseline: COVID dummy at outcome date` = TRUE)
res <- lapply(versions, function(cv) setNames(lapply(outs, run1, covid = cv), outs))

# ---- figure ----------------------------------------------------------------------------------
pair <- function(s) {
  rs <- lapply(res, function(r) r[[s]])
  yl <- range(unlist(lapply(rs, function(r) c(r$lo90, r$hi90))))
  Map(function(r, nm) plot_irf(r, sprintf("%s\n%s", labs[s], nm)) + coord_cartesian(ylim = yl), rs, names(res))
}
note <- paste("Per 1-SD of the CPU index. Cumulative % change in the level. Lag-augmented LP, p = 5, HC3, h = 0-12;",
              "controls: EPU, world dairy prices, GDP, inflation, OCR, drought, quarter dummies; CPU ordered first.",
              "Values deflated by the CPI. Tractors: OECD + ASEAN + GCC; fertiliser: APEC + EU + GCC.",
              "Dark band 68%, light band 90%.")
suppressMessages(save_panel(unlist(lapply(outs, pair), recursive = FALSE),
                            file.path("output", "figures", "fig_D_farm_invest.png"),
                            ncol = 2, width = 9, height = 16, caption = note))

# ---- tables ----------------------------------------------------------------------------------
tab <- do.call(rbind, lapply(outs, function(s) do.call(rbind, Map(function(r, nm)
  cbind(series = s, version = nm, r[[s]][, c("h", "beta", "se", "lo90", "hi90", "lo68", "hi68", "nobs")]),
  res, names(res)))))
num <- sapply(tab, is.numeric); tab[num] <- lapply(tab[num], round, 2)
write.csv(tab, file.path("output", "tables", "D_farm_invest_irfs.csv"), row.names = FALSE)

cat("\n=== Farm investment outcomes, h0-12 ===\n")
for (s in outs) for (nm in names(res)) { r <- tab[tab$series == s & tab$version == nm, ]
  cat(sprintf("%-9s %-38s min %7.2f at h%-2d max %6.2f at h%-2d sig90: %-10s sig68: %s\n", s, nm,
              min(r$beta), r$h[which.min(r$beta)], max(r$beta), r$h[which.max(r$beta)],
              paste(r$h[r$hi90 < 0 | r$lo90 > 0], collapse = ","), paste(r$h[r$hi68 < 0 | r$lo68 > 0], collapse = ","))) }

rob <- list(
  `Baseline`                         = lapply(outs, pool1),
  `Baseline, average h6-9`           = lapply(outs, pool1, hs = 6:9),
  `Full sample, average h6-9`        = lapply(outs, pool1, covid = FALSE, hs = 6:9),
  `Full sample, no COVID control`    = lapply(outs, pool1, covid = FALSE),
  `CPU ordered last`                 = lapply(outs, pool1, contemp_extra = ctrlB),
  `No quarter dummies`               = lapply(outs, pool1, exog = NULL),
  `Alternative country aggregation`  = lapply(c("trac_alt", "fert_alt"), pool1),
  `Nominal values`                   = lapply(c("fb_val_nom", "trac_nom", "fert_nom"), pool1),
  `4-quarter moving sums`            = lapply(c("fb_val_s4", "trac_s4", "fert_s4"), pool1))
pt <- do.call(rbind, Map(function(l, nm) cbind(spec = nm, do.call(rbind, l)), rob, names(rob)))
write.csv(pt, file.path("output", "tables", "D_farm_invest_pooled_h2_5.csv"), row.names = FALSE)
cat("\n=== Pooled h2-5 unless stated (cumulative %, per 1-SD CPU) ===\n"); print(pt, row.names = FALSE, digits = 3)
