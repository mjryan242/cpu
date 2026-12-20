# 15_fert_price.R
# Uses the Stats NZ farm expense price index for fertiliser (FPI, "Fertiliser, lime and seeds", all farms;
# tracks the fertiliser-only index, available from 2013Q4, with correlation 0.998 in quarterly growth) to
#   (1) turn fertiliser imports into an approximate volume: fert_vol = dlog(imports CIF) - dlog(FPI fertiliser)
#   (2) estimate the response of the real farm-gate fertiliser price to a CPU shock
#   (3) add fertiliser price inflation to W in the baseline survey and ag GDP LPs, to check that input-cost
#       shocks (notably 2022) are not driving the results.
# Baseline system throughout: lag-augmented LP, p = 5, HC3, h = 0..12, CPU ordered first, drought contemp + lags;
# full sample and baseline (COVID dummy at the outcome date).

source(file.path("R", "lp_functions.R"))
source(file.path("R", "plot_functions.R"))
suppressMessages(library(sandwich))
pb <- read.csv(file.path("data", "panel_b.csv"))
fi <- read.csv(file.path("data", "farm_invest.csv"))
pb <- merge(pb, fi, by = "quarter", all.x = TRUE)
pb <- pb[order(pb$year, pb$qtr), ]
g  <- function(x) c(NA, 100 * diff(log(x)))

pb$fert_vol   <- g(pb$fert_cif) - g(pb$fpi_fls)      # approximate import volume
pb$fert_vol_B <- g(pb$fert_cif_alt) - g(pb$fpi_fls)  # alternative country aggregation
pb$fpi_g      <- g(pb$fpi_fls)                       # nominal fertiliser price inflation (control)
pb$fpi_real   <- g(pb$fpi_fls) - pb$infl             # real fertiliser price (outcome)
pb$trac       <- g(pb$trac_cif) - pb$infl             # real tractor imports (for the paper figure)
for (k in 2:4) pb[[paste0("q", k)]] <- as.numeric(pb$qtr == k)
seas  <- c("q2", "q3", "q4")
ctrlB <- c("epu", "dairy_w", "gdp", "infl", "ocr")
est   <- !is.na(pb$cpu) & !is.na(pb$fpi_g) & !is.na(pb$fert_vol)
cat(sprintf("Fertiliser price inflation: sd %.2f%% q/q; corr with dairy_w %.2f, with cpu %.2f\n",
            sd(pb$fpi_g[est]), cor(pb$fpi_g[est], pb$dairy_w[est]), cor(pb$fpi_g[est], pb$cpu[est])))
cat(sprintf("sd of q/q growth: imports value %.1f%%, implied volume %.1f%%\n",
            sd(g(pb$fert_cif)[est]), sd(pb$fert_vol[est])))

versions <- c(`Full sample, no COVID control` = FALSE, `Baseline: COVID dummy at outcome date` = TRUE)
lp1 <- function(s, covid, ctrl = ctrlB, cumulative = TRUE, exog = NULL, contemp_extra = NULL)
  lp_la(pb, s, "cpu", lagvars = c(ctrl, s, "drought"), p = 5, H = 12, cumulative = cumulative,
        contemp = unique(c("drought", contemp_extra)), exog = exog, outcome_exog = if (covid) "covid" else NULL)
pool1 <- function(s, covid = TRUE, ctrl = ctrlB, cumulative = TRUE, exog = NULL, hs = 2:5, contemp_extra = NULL)
  lp_pooled(pb, s, "cpu", lagvars = c(ctrl, s, "drought"), p = 5, hs = hs, cumulative = cumulative,
            contemp = unique(c("drought", contemp_extra)), exog = exog, outcome_exog = if (covid) "covid" else NULL)
sig <- function(r) sprintf("min %7.2f at h%-2d max %6.2f at h%-2d sig90: %-10s sig68: %s",
  min(r$beta), r$h[which.min(r$beta)], max(r$beta), r$h[which.max(r$beta)],
  paste(r$h[r$hi90 < 0 | r$lo90 > 0], collapse = ","), paste(r$h[r$hi68 < 0 | r$lo68 > 0], collapse = ","))

# ---- (1)-(2) fertiliser volume and real price -----------------------------------------------------
fr <- list(fert_vol = lapply(versions, function(cv) lp1("fert_vol", cv, exog = seas)),
           fpi_real = lapply(versions, function(cv) lp1("fpi_real", cv)))
flabs <- c(fert_vol = "Fertiliser import volume (% level)", fpi_real = "Real farm-gate fertiliser price (% level)")
cat("\n=== Fertiliser volume and price, h0-12 ===\n")
for (s in names(fr)) for (nm in names(versions)) cat(sprintf("%-9s %-38s %s\n", s, nm, sig(fr[[s]][[nm]])))
pairf <- function(s) { yl <- range(unlist(lapply(fr[[s]], function(r) c(r$lo90, r$hi90))))
  Map(function(r, nm) plot_irf(r, sprintf("%s\n%s", flabs[s], nm)) + coord_cartesian(ylim = yl), fr[[s]], names(versions)) }
fnote <- paste("Per 1-SD of the CPU index. Cumulative % change in the level. Lag-augmented LP, p = 5, HC3; controls: EPU,",
               "world dairy prices, GDP, inflation, OCR, drought; CPU ordered first. Volume = fertiliser imports (APEC + EU + GCC,",
               "CIF) deflated by the Stats NZ farm expense price index for fertiliser, lime and seeds; quarter dummies included.",
               "Price deflated by the CPI. Dark band 68%, light band 90%.")
suppressMessages(save_panel(c(pairf("fert_vol"), pairf("fpi_real")), file.path("output", "figures", "fig_D_fert_volume_price.png"),
                            ncol = 2, width = 9, height = 7.6, caption = fnote))

# ---- (3) baseline outcomes with a fertiliser price control -----------------------------------------
outs <- c("ag_invint", "ag_activity", "ag_export", "gdp_ag")
labs <- c(ag_invint = "Ag investment intentions (net %)", ag_activity = "Ag own-activity expectations (net %)",
          ag_export = "Ag export intentions (net %)", gdp_ag = "Agriculture GDP, cumulative (% level)")
cv_b <- list(`Baseline` = ctrlB, `Baseline + fertiliser price` = c(ctrlB, "fpi_g"))
res <- lapply(cv_b, function(ctrl) setNames(lapply(outs, function(s) lp1(s, TRUE, ctrl, cumulative = s == "gdp_ag")), outs))
cat("\n=== Baseline vs baseline + fertiliser price (COVID dummy), h0-12 ===\n")
for (s in outs) for (nm in names(res)) cat(sprintf("%-12s %-28s %s\n", s, nm, sig(res[[nm]][[s]])))
pair <- function(s) { rs <- lapply(res, function(r) r[[s]]); yl <- range(unlist(lapply(rs, function(r) c(r$lo90, r$hi90))))
  Map(function(r, nm) plot_irf(r, sprintf("%s\n%s", labs[s], nm)) + coord_cartesian(ylim = yl), rs, names(res)) }
note <- paste("Per 1-SD of the CPU index. Lag-augmented LP, p = 5, HC3, h = 0-12; controls: EPU, world dairy prices, GDP,",
              "inflation, OCR, drought; COVID dummy at the outcome date; CPU ordered first. Right column adds the quarterly",
              "% change in the Stats NZ farm expense price index for fertiliser, lime and seeds, 5 lags. Dark band 68%, light band 90%.")
suppressMessages(save_panel(unlist(lapply(outs, pair), recursive = FALSE), file.path("output", "figures", "fig_B_fertprice_control.png"),
                            ncol = 2, width = 9, height = 13, caption = note))

# ---- tables ------------------------------------------------------------------------------------------
tb <- rbind(
  do.call(rbind, lapply(names(fr), function(s) do.call(rbind, Map(function(r, nm)
    cbind(series = s, version = nm, r[, c("h", "beta", "se", "lo90", "hi90", "lo68", "hi68", "nobs")]), fr[[s]], names(versions))))),
  do.call(rbind, lapply(outs, function(s) do.call(rbind, Map(function(r, nm)
    cbind(series = s, version = nm, r[[s]][, c("h", "beta", "se", "lo90", "hi90", "lo68", "hi68", "nobs")]), res, names(res))))))
num <- sapply(tb, is.numeric); tb[num] <- lapply(tb[num], round, 2)
write.csv(tb, file.path("output", "tables", "D_fert_price_irfs.csv"), row.names = FALSE)

pt <- rbind(
  cbind(spec = "Fertiliser volume, baseline",              pool1("fert_vol", exog = seas)),
  cbind(spec = "Fertiliser volume, baseline, h6-9",        pool1("fert_vol", exog = seas, hs = 6:9)),
  cbind(spec = "Fertiliser volume, full sample",           pool1("fert_vol", covid = FALSE, exog = seas)),
  cbind(spec = "Fertiliser volume, alt. aggregation",      pool1("fert_vol_B", exog = seas)),
  cbind(spec = "Fertiliser volume, CPU ordered last",      pool1("fert_vol", exog = seas, contemp_extra = ctrlB)),
  cbind(spec = "Real fertiliser price, baseline",          pool1("fpi_real")),
  cbind(spec = "Real fertiliser price, baseline, h6-9",    pool1("fpi_real", hs = 6:9)),
  do.call(rbind, lapply(names(cv_b), function(nm) cbind(spec = nm,
    do.call(rbind, lapply(outs, function(s) pool1(s, ctrl = cv_b[[nm]], cumulative = s == "gdp_ag")))))),
  cbind(spec = "Baseline + fertiliser price, CPU ordered last",
        do.call(rbind, lapply(outs, function(s) pool1(s, ctrl = c(ctrlB, "fpi_g"), cumulative = s == "gdp_ag",
                                                       contemp_extra = c(ctrlB, "fpi_g"))))))
write.csv(pt, file.path("output", "tables", "D_fert_price_pooled.csv"), row.names = FALSE)
cat("\n=== Pooled h2-5 unless stated ===\n"); print(pt, row.names = FALSE, digits = 3)

# ---- paper figure: tractor imports and fertiliser import volume (no embedded caption) ---------------
tr_res <- lapply(versions, function(cv) lp1("trac", cv, exog = seas))
plabs  <- c(trac = "Tractor imports, real (% level)", fert_vol = "Fertiliser import volume (% level)")
pr <- list(trac = tr_res, fert_vol = fr$fert_vol)
pairp <- function(s) { yl <- range(unlist(lapply(pr[[s]], function(r) c(r$lo90, r$hi90))))
  Map(function(r, nm) plot_irf(r, sprintf("%s\n%s", plabs[s], nm)) + coord_cartesian(ylim = yl), pr[[s]], names(versions)) }
dir.create(file.path("paper", "figures"), recursive = TRUE, showWarnings = FALSE)
suppressMessages(save_panel(c(pairp("trac"), pairp("fert_vol")), file.path("paper", "figures", "fig_D_tractor_fert.png"),
                            ncol = 2, width = 9, height = 6.4))
cat("\n=== Tractor imports (real), h0-12 ===\n")
for (nm in names(versions)) cat(sprintf("%-38s %s\n", nm, sig(tr_res[[nm]])))
