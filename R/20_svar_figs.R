# 20_svar_figs.R
# SVAR alternative to the expectations figure (fig_B_surveys) and the output figure (fig_B_gdp), combined in one
# figure (fig_svar_combined): three survey balances, agriculture GDP and food & beverage manufacturing GDP.
#
# One recursive VAR per outcome, mirroring the LP information set in 16_paper_figs.R:
#   y_t = [CPU, EPU, world dairy price growth, GDP growth, inflation, OCR, outcome]'   (CPU ordered first)
#   y_t = c + sum_{j=1..p} A_j y_{t-j} + G' x_t + u_t,   p = 5
#   x_t = drought (contemporaneous + 5 lags); COVID lockdown dummy (baseline only).
# Identification: Cholesky decomposition of Var(u) with CPU first. The shock is scaled to raise the CPU index by
# one (i.e. one standard deviation of the standardised index) on impact, the same scale as the LP coefficient.
# Survey balances are reported in levels; growth outcomes are cumulated (% change in the level).
# Bands: percentile intervals from a recursive-design wild bootstrap (Rademacher weights, common across
# equations within a quarter; Goncalves & Kilian 2004), 90% and 68%, exogenous variables held fixed.
# Residuals are rescaled by 1/(1 - leverage) before resampling (the HC3 analogue; MacKinnon 2013), so the
# bands are on the same conservative footing as the HC3 local projections. Without the rescaling the
# bootstrap reproduces HC0 errors, which with 44 regressors and 99 observations are about half as wide.

source(file.path("R", "lp_functions.R"))
source(file.path("R", "plot_functions.R"))
res_lp <- readRDS(file.path("output", "phaseB_results.rds"))
pb <- read.csv(file.path("data", "panel_b.csv"))
ctrlB <- c("epu", "dairy_w", "gdp", "infl", "ocr")
P_LAG <- 5; H <- 12; NBOOT <- 2000

# ---- estimator -------------------------------------------------------------------------------
# returns list(irf = n x (H+1) responses to the unit CPU shock, maxroot = largest companion root)
var_fit <- function(Y, Z, p) {
  n <- ncol(Y); TT <- nrow(Y)
  X <- cbind(1, do.call(cbind, lapply(seq_len(p), function(l) Y[(p + 1 - l):(TT - l), , drop = FALSE])),
             Z[(p + 1):TT, , drop = FALSE])
  Yd <- Y[(p + 1):TT, , drop = FALSE]
  B <- qr.solve(X, Yd)
  U <- Yd - X %*% B
  lev <- rowSums((X %*% solve(crossprod(X))) * X)               # leverage, for the HC3-type bootstrap
  list(B = B, U = U, X = X, lev = lev, Sigma = crossprod(U) / (nrow(Yd) - ncol(X)), n = n, p = p)
}
var_irf <- function(f, H) {
  n <- f$n; p <- f$p
  A <- lapply(seq_len(p), function(j) t(f$B[1 + (j - 1) * n + seq_len(n), , drop = FALSE]))
  s <- t(chol(f$Sigma))[, 1]; s <- s / s[1]                     # Cholesky, CPU first, unit impact on CPU
  Psi <- vector("list", H + 1); Psi[[1]] <- diag(n)
  for (h in seq_len(H)) Psi[[h + 1]] <- Reduce(`+`, lapply(seq_len(min(h, p)), function(j) A[[j]] %*% Psi[[h + 1 - j]]))
  comp <- rbind(do.call(cbind, A), cbind(diag(n * (p - 1)), matrix(0, n * (p - 1), n)))
  list(irf = sapply(Psi, function(P) P %*% s), maxroot = max(Mod(eigen(comp, only.values = TRUE)$values)))
}
svar1 <- function(outcome, covid, exog = NULL, cumulative = FALSE, p = P_LAG, nboot = NBOOT, seed = 20261221) {
  endo <- unique(c("cpu", ctrlB, outcome))
  z0 <- c("drought", if (covid) "covid", exog)
  d <- pb[complete.cases(pb[, c(endo, z0)]), ]
  stopifnot(all(diff(d$year * 4 + d$qtr) == 1))                 # contiguous sample
  for (l in seq_len(p)) d[[paste0("drought_L", l)]] <- shift_vec(d$drought, l)   # NA only in the p initial rows
  zv <- c(z0, paste0("drought_L", seq_len(p)))
  Y <- as.matrix(d[, endo]); Z <- as.matrix(d[, zv])
  f <- var_fit(Y, Z, p); ir <- var_irf(f, H)
  out_row <- function(irf) { r <- irf[length(endo), ]; if (cumulative) cumsum(r) else r }
  # recursive-design wild bootstrap
  set.seed(seed); n <- f$n; TT <- nrow(Y)
  fitted_part <- function(Ys, t) {                                # c + sum A_j y_{t-j} + G'z_t, row t of Ys
    x <- c(1, as.vector(t(Ys[t - seq_len(p), , drop = FALSE])), Z[t, ])
    drop(x %*% f$B)
  }
  boot <- matrix(NA, nboot, H + 1)
  for (b in seq_len(nboot)) {
    eta <- sample(c(-1, 1), nrow(f$U), replace = TRUE)
    Us <- (f$U / (1 - f$lev)) * eta                             # HC3-type residual rescaling
    Ys <- Y
    for (t in (p + 1):TT) Ys[t, ] <- fitted_part(Ys, t) + Us[t - p, ]
    boot[b, ] <- out_row(var_irf(var_fit(Ys, Z, p), H)$irf)
  }
  q <- function(pr) apply(boot, 2, quantile, pr)
  list(res = data.frame(h = 0:H, beta = out_row(ir$irf), lo90 = q(0.05), hi90 = q(0.95),
                        lo68 = q(0.16), hi68 = q(0.84), nobs = TT - p),
       maxroot = ir$maxroot, sample = range(d$quarter))
}

# ---- estimate --------------------------------------------------------------------------------
versions <- c(`Full sample, no COVID control` = FALSE, `Baseline: COVID dummy` = TRUE)
lp_names <- c("Full sample, no COVID control", "B baseline")
spec <- list(ag_invint = list(cum = FALSE), ag_activity = list(cum = FALSE), ag_export = list(cum = FALSE),
             gdp_ag = list(cum = TRUE), gdp_foodbev = list(cum = TRUE))
S <- lapply(names(spec), function(s) lapply(versions, function(cv)
  svar1(s, cv, exog = spec[[s]]$exog, cumulative = spec[[s]]$cum)))
names(S) <- names(spec)
saveRDS(S, file.path("output", "svar_results.rds"))
R <- lapply(S, function(x) lapply(x, `[[`, "res"))

cat("\n=== SVAR diagnostics ===\n")
for (s in names(S)) for (nm in names(versions))
  cat(sprintf("%-12s %-30s sample %s-%s  T = %d  max root %.3f\n", s, nm, S[[s]][[nm]]$sample[1],
              S[[s]][[nm]]$sample[2], S[[s]][[nm]]$res$nobs[1], S[[s]][[nm]]$maxroot))

# ---- figures ---------------------------------------------------------------------------------
labs <- c(ag_invint = "Ag investment intentions (net %)", ag_activity = "Ag own-activity expectations (net %)",
          ag_export = "Ag export intentions (net %)", gdp_ag = "Agriculture GDP (% level)",
          gdp_foodbev = "Food & beverage manufacturing GDP (% level)")
pair <- function(s) {
  yl <- range(unlist(lapply(R[[s]], function(r) c(r$lo90, r$hi90))))
  Map(function(r, nm) plot_irf(r, sprintf("%s\n%s", labs[s], nm)) + coord_cartesian(ylim = yl), R[[s]], names(versions))
}
cap <- paste("Recursive SVAR, CPU ordered first: [CPU, EPU, world dairy price growth, GDP growth, inflation, OCR,",
  "outcome], 5 lags, drought (contemporaneous + 5 lags) exogenous; baseline adds the COVID lockdown dummy.",
  "Shock raises CPU by one standard deviation on impact. Bands: 90% (light) and 68% (dark) recursive-design wild",
  "bootstrap percentile intervals (HC3-type residual rescaling), 2,000 replications.")
pl <- unlist(lapply(names(spec), pair), recursive = FALSE)
suppressMessages(save_panel(pl, file.path("output", "figures", "fig_svar_combined.png"), ncol = 2, width = 9,
                            height = 16.4, caption = cap))
suppressMessages(save_panel(pl, file.path("paper", "figures", "fig_svar_combined.png"), ncol = 2, width = 9, height = 16))

# LP vs SVAR overlay (baseline), for checking
lp_paper <- read.csv(file.path("output", "tables", "paper_fig_irfs.csv"))
ov <- lapply(names(spec), function(s) {
  lp <- lp_paper[lp_paper$series == s & lp_paper$version == "Baseline: COVID dummy at outcome date", ]
  cols <- c("h", "beta", "lo90", "hi90", "lo68", "hi68")
  plot_irf_compare(list(`Local projection` = lp[, cols], SVAR = R[[s]][["Baseline: COVID dummy"]][, cols]), labs[s])
})
suppressMessages(save_panel(ov, file.path("output", "figures", "fig_svar_vs_lp.png"), ncol = 2, width = 9, height = 9.6,
                            caption = "Baseline (COVID dummy). 90% bands: LP (HC3, normal) and SVAR (wild bootstrap percentile)."))

# ---- tables ----------------------------------------------------------------------------------
tab <- do.call(rbind, lapply(names(R), function(s) do.call(rbind, Map(function(r, nm)
  cbind(series = s, version = nm, r), R[[s]], names(versions)))))
num <- sapply(tab, is.numeric); tab[num] <- lapply(tab[num], round, 2)
write.csv(tab, file.path("output", "tables", "svar_fig_irfs.csv"), row.names = FALSE)
sig <- function(r) sprintf("min %7.2f at h%-2d max %6.2f at h%-2d sig90: %-12s sig68: %s",
  min(r$beta), r$h[which.min(r$beta)], max(r$beta), r$h[which.max(r$beta)],
  paste(r$h[r$hi90 < 0 | r$lo90 > 0], collapse = ","), paste(r$h[r$hi68 < 0 | r$lo68 > 0], collapse = ","))
cat("\n=== SVAR responses h0-12 ===\n")
for (s in names(R)) for (nm in names(versions)) cat(sprintf("%-12s %-30s %s\n", s, nm, sig(R[[s]][[nm]])))
