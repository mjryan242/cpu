# 16_paper_figs.R
# Main-text figures for the paper (no embedded captions; captions are in paper/main.tex):
#   fig_B_surveys.png      Figure 2: investment intentions, own-activity expectations, export intentions
#   fig_B_gdp.png          Figure 3: agriculture GDP, food & beverage manufacturing GDP, total real GDP
#                          (total GDP: official Stats NZ GDP(P), chain volume, seasonally adjusted)
#   fig_D_invest_imports.png  farm building consents (floor area and number), farm machinery imports, fertiliser volume
#                          (consents: seasonally adjusted here; imports: built and seasonally adjusted in
#                          21_farm_machinery.R and 22_fertiliser.R)
# Each row: full sample without a COVID control (left) vs baseline with the COVID dummy at the outcome date (right).
# Baseline system: lag-augmented LP, p = 5, HC3, h = 0..12; W = [CPU, EPU, world dairy, GDP, inflation, OCR, own];
# drought contemporaneous + 5 lags; CPU ordered first. GDP and import/consent outcomes are cumulative % changes in
# the level. Consents are seasonally adjusted as the imports are: robust STL on logs (s.window = 11), seasonal removed.
# Survey and sector-GDP responses are read from 04_phaseB.R; total GDP, consents and imports are estimated here.

source(file.path("R", "lp_functions.R"))
source(file.path("R", "plot_functions.R"))
suppressMessages(library(sandwich))
res <- readRDS(file.path("output", "phaseB_results.rds"))
pb  <- read.csv(file.path("data", "panel_b.csv"))
fi  <- read.csv(file.path("data", "farm_invest.csv"))
pb  <- pb[order(pb$year, pb$qtr), ]
g   <- function(x) c(NA, 100 * diff(log(x)))
# growth rates are computed on the full series before matching, so that growth in 2000 Q1 is defined
stopifnot(fi$quarter[1] == "1999 Q1", !anyNA(fi$fb_floor_new), !anyNA(fi$fb_n_new),
          all(diff(as.numeric(substr(fi$quarter, 1, 4)) * 4 + as.numeric(substr(fi$quarter, 7, 7))) == 1))
sa  <- function(x, sw = 11) {                   # multiplicative adjustment: STL on logs, as in 21_farm_machinery.R
  y <- ts(log(x), start = c(1999, 1), frequency = 4)
  exp(as.numeric(y - stl(y, s.window = sw, robust = TRUE)$time.series[, "seasonal"]))
}
pb$fb_floor <- g(sa(fi$fb_floor_new))[match(pb$quarter, fi$quarter)]   # floor area of new farm buildings consented, seas. adj.
pb$fb_n     <- g(sa(fi$fb_n_new))[match(pb$quarter, fi$quarter)]       # number of new farm buildings consented, seas. adj.
fm <- read.csv(file.path("data", "farm_machinery.csv"))      # quarterly, consecutive quarters, from 1998 Q3
pb$mach     <- (g(fm$mach_sa) - g(fm$p_defl))[match(pb$quarter, fm$quarter)]   # real farm machinery imports, seas. adj.
ft <- read.csv(file.path("data", "fertiliser_imports.csv"))
pb$fert_vol <- (g(ft$fert_sa) - g(ft$p_fert))[match(pb$quarter, ft$quarter)]   # fertiliser + phosphate rock, seas. adj. / FPI
go <- read.csv(file.path("..", "final", "GDP_P.csv"), check.names = FALSE)   # Stats NZ GDP(P), $m, chain volume, seasonally adjusted
names(go) <- c("q", "lvl"); go$quarter <- sub("Q", " Q", go$q)
go$gdp_p <- c(NA, 100 * diff(log(as.numeric(gsub(",", "", go$lvl)))))
pb <- merge(pb, go[, c("quarter", "gdp_p")], by = "quarter", all.x = TRUE)
pb <- pb[order(pb$year, pb$qtr), ]
ctrlB <- c("epu", "dairy_w", "gdp", "infl", "ocr")

versions <- c(`Full sample, no COVID control` = FALSE, `Baseline: COVID dummy at outcome date` = TRUE)
phaseB_names <- c(`Full sample, no COVID control` = "Full sample, no COVID control",
                  `Baseline: COVID dummy at outcome date` = "B baseline")
lp1 <- function(s, covid, exog = NULL)
  lp_la(pb, s, "cpu", lagvars = c(ctrlB, s, "drought"), p = 5, H = 12, cumulative = TRUE,
        contemp = "drought", exog = exog, outcome_exog = if (covid) "covid" else NULL)
pool1 <- function(s, covid, exog = NULL, hs = 2:5)
  lp_pooled(pb, s, "cpu", lagvars = c(ctrlB, s, "drought"), p = 5, hs = hs, cumulative = TRUE,
            contemp = "drought", exog = exog, outcome_exog = if (covid) "covid" else NULL)

R <- list()
for (s in c("ag_invint", "ag_activity", "ag_export", "gdp_ag", "gdp_foodbev"))
  R[[s]] <- lapply(phaseB_names, function(v) res[[v]][[s]])
R$gdp_p    <- lapply(versions, function(cv) lp1("gdp_p", cv))   # W keeps the dissertation GDP control
R$fb_floor <- lapply(versions, function(cv) lp1("fb_floor", cv))
R$fb_n     <- lapply(versions, function(cv) lp1("fb_n", cv))
R$mach     <- lapply(versions, function(cv) lp1("mach", cv))
R$fert_vol <- lapply(versions, function(cv) lp1("fert_vol", cv))

labs <- c(ag_invint = "Ag investment intentions (net %)", ag_activity = "Ag own-activity expectations (net %)",
          ag_export = "Ag export intentions (net %)", gdp_ag = "Agriculture GDP (% level)",
          gdp_foodbev = "Food & beverage manufacturing GDP (% level)", gdp_p = "Real GDP (% level)",
          fb_floor = "Farm building consents, floor area (% level)",
          fb_n = "Farm building consents, number (% level)",
          mach = "Farm machinery imports, real (% level)", fert_vol = "Fertiliser imports, real (% level)")
pair <- function(s) {
  yl <- range(unlist(lapply(R[[s]], function(r) c(r$lo90, r$hi90))))
  Map(function(r, nm) plot_irf(r, sprintf("%s\n%s", labs[s], nm)) + coord_cartesian(ylim = yl), R[[s]], names(versions))
}
figs <- list(fig_B_surveys = c("ag_invint", "ag_activity", "ag_export"),
             fig_B_gdp = c("gdp_ag", "gdp_foodbev", "gdp_p"),
             fig_D_invest_imports = c("fb_floor", "fb_n", "mach", "fert_vol"))
dir.create(file.path("paper", "figures"), recursive = TRUE, showWarnings = FALSE)
for (f in names(figs))
  suppressMessages(save_panel(unlist(lapply(figs[[f]], pair), recursive = FALSE),
                              file.path("paper", "figures", paste0(f, ".png")), ncol = 2, width = 9,
                              height = 3.2 * length(figs[[f]])))

# ---- tables and printed summary ---------------------------------------------------------------
sig <- function(r) sprintf("min %7.2f at h%-2d max %6.2f at h%-2d sig90: %-10s sig68: %s",
  min(r$beta), r$h[which.min(r$beta)], max(r$beta), r$h[which.max(r$beta)],
  paste(r$h[r$hi90 < 0 | r$lo90 > 0], collapse = ","), paste(r$h[r$hi68 < 0 | r$lo68 > 0], collapse = ","))
tab <- do.call(rbind, lapply(names(R), function(s) do.call(rbind, Map(function(r, nm)
  cbind(series = s, version = nm, r[, c("h", "beta", "se", "lo90", "hi90", "lo68", "hi68", "nobs")]), R[[s]], names(versions)))))
num <- sapply(tab, is.numeric); tab[num] <- lapply(tab[num], round, 2)
write.csv(tab, file.path("output", "tables", "paper_fig_irfs.csv"), row.names = FALSE)
cat("\n=== Paper figures: responses h0-12 ===\n")
for (s in names(R)) for (nm in names(versions)) cat(sprintf("%-11s %-38s %s\n", s, nm, sig(R[[s]][[nm]])))

new_series <- list(gdp_p = NULL, fb_floor = NULL, fb_n = NULL, mach = NULL, fert_vol = NULL)
P <- do.call(rbind, lapply(names(new_series), function(s) do.call(rbind, lapply(c(2, 6), function(h0)
  do.call(rbind, Map(function(cv, nm) cbind(version = nm, hs = sprintf("h%d-%d", h0, h0 + 3),
    pool1(s, cv, exog = new_series[[s]], hs = h0:(h0 + 3))), versions, names(versions)))))))
P[c("avg", "se", "t", "p")] <- lapply(P[c("avg", "se", "t", "p")], round, 3)
write.csv(P, file.path("output", "tables", "paper_fig_pooled.csv"), row.names = FALSE)
cat("\n=== Pooled average responses (total GDP, consents, imports) ===\n"); print(P, row.names = FALSE)
