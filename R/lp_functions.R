# lp_functions.R
# Lag-augmented local projections (Montiel Olea & Plagborg-Moller 2021, Econometrica)
# with heteroskedasticity-robust (Eicker-Huber-White) standard errors.
#
#   z_{t+h} = a_h + b_h * shock_t + sum_{l=1..p} G_{h,l}' W_{t-l}
#             + C_h' X_t (optional contemporaneous controls) + D_h' E_t (exogenous) + u
#
# z_{t+h} = y_{t+h}                     (cumulative = FALSE; levels / survey balances)
#         = sum_{k=0..h} y_{t+k}        (cumulative = TRUE;  growth rates -> % level change)
#
# With the shock ordered first (no contemporaneous controls) this is the LP analogue of a
# recursive SVAR with uncertainty ordered first. Lag augmentation: include p lags of every
# variable in W (shock and outcome included); MOPM show EHW errors are then valid without
# HAC corrections, uniformly over horizons that are not too long relative to T.

suppressMessages(library(sandwich))

# shift a vector: k > 0 lags (x_{t-k}), k < 0 leads (x_{t+|k|})
shift_vec <- function(x, k) {
  n <- length(x)
  if (k == 0) return(x)
  if (k > 0) return(c(rep(NA, k), x[seq_len(n - k)]))
  k <- -k
  c(x[(k + 1):n], rep(NA, k))
}

# Outcome-date terms. For a variable x, the value "aligned with the outcome" at horizon h is
#   x_{t+h}                 (cumulative = FALSE)
#   sum_{k=0..h} x_{t+k}    (cumulative = TRUE)
# so an outcome-date control (e.g. a COVID lockdown dummy) is transformed exactly like the outcome.
align_h <- function(x, h, cumulative) {
  if (cumulative) Reduce(`+`, lapply(0:h, function(k) shift_vec(x, -k))) else shift_vec(x, -h)
}
# TRUE if the outcome window at horizon h touches a flagged date (t+h, or any of t..t+h if cumulative)
touches_h <- function(flag, h, cumulative) {
  ks <- if (cumulative) 0:h else h
  hit <- Reduce(`|`, lapply(ks, function(k) { f <- shift_vec(flag, -k); !is.na(f) & f }))
  hit
}
# build the h-invariant regressor block
build_X <- function(data, shock, lagvars, p, contemp, exog) {
  X <- data.frame(shock_t = data[[shock]])
  for (v in lagvars) for (l in seq_len(p)) X[[paste0(v, "_L", l)]] <- shift_vec(data[[v]], l)
  for (v in contemp) X[[paste0(v, "_t")]] <- data[[v]]
  for (v in exog)    X[[paste0(v, "_exog")]] <- data[[v]]
  X
}
# fit on complete cases, dropping regressors that are constant in the estimation sample
# (e.g. a COVID control in a pre-2020 subsample)
fit_lp <- function(d, vcov_type) {
  d <- d[complete.cases(d), , drop = FALSE]
  keep <- c(TRUE, vapply(d[-1], function(x) length(unique(x)) > 1, logical(1)))   # z always kept
  keep[names(d) == "shock_t"] <- TRUE
  d <- d[, keep, drop = FALSE]
  fit <- lm(z ~ ., data = d)
  list(fit = fit, d = d, V = vcovHC(fit, type = vcov_type))
}

# outcome_exog: variables entered as outcome-date controls (aligned like the outcome at each h)
# drop_dates:   logical vector over rows; observations whose outcome window touches a TRUE row
#               are excluded (lagged regressors are left untouched)
lp_la <- function(data, outcome, shock = "cpu", lagvars, p = 5, H = 12,
                  h_min = 0, cumulative = FALSE, contemp = NULL, exog = NULL,
                  outcome_exog = NULL, drop_dates = NULL,
                  vcov_type = "HC3", shock_lag0_only = TRUE) {
  stopifnot(all(c(outcome, shock, lagvars, contemp, exog, outcome_exog) %in% names(data)))
  lagvars <- unique(c(shock, outcome, lagvars))   # lag augmentation: shock + outcome always lagged
  y <- data[[outcome]]
  X <- build_X(data, shock, lagvars, p, contemp, exog)

  out <- vector("list", H - h_min + 1)
  for (h in h_min:H) {
    z <- align_h(y, h, cumulative)
    d <- cbind(z = z, X)
    for (v in outcome_exog) d[[paste0(v, "_out")]] <- align_h(data[[v]], h, cumulative)
    if (!is.null(drop_dates)) d$z[touches_h(drop_dates, h, cumulative)] <- NA
    ff <- fit_lp(d, vcov_type); fit <- ff$fit; V <- ff$V; d <- ff$d
    b <- unname(coef(fit)["shock_t"])
    se <- unname(sqrt(V["shock_t", "shock_t"]))
    out[[h - h_min + 1]] <- data.frame(
      h = h, beta = b, se = se,
      lo90 = b - qnorm(0.95) * se, hi90 = b + qnorm(0.95) * se,
      lo68 = b - se, hi68 = b + se,
      nobs = nrow(d), k = length(coef(fit))
    )
  }
  res <- do.call(rbind, out)
  attr(res, "spec") <- list(outcome = outcome, shock = shock, lagvars = lagvars, p = p,
                            cumulative = cumulative, contemp = contemp, exog = exog,
                            outcome_exog = outcome_exog, vcov_type = vcov_type)
  res
}

# Pooled average response over horizons hs (one regression; dependent = mean_{h in hs} z_{t+h}),
# same regressors as lp_la. Avoids horizon-by-horizon multiple testing.
lp_pooled <- function(data, outcome, shock = "cpu", lagvars, p = 5, hs = 2:5,
                      cumulative = FALSE, contemp = NULL, exog = NULL,
                      outcome_exog = NULL, drop_dates = NULL, vcov_type = "HC3") {
  lagvars <- unique(c(shock, outcome, lagvars))
  avg_h <- function(x) Reduce(`+`, lapply(hs, function(h) align_h(x, h, cumulative))) / length(hs)
  z <- avg_h(data[[outcome]])
  d <- cbind(z = z, build_X(data, shock, lagvars, p, contemp, exog))
  for (v in outcome_exog) d[[paste0(v, "_out")]] <- avg_h(data[[v]])
  if (!is.null(drop_dates)) d$z[Reduce(`|`, lapply(hs, function(h) touches_h(drop_dates, h, cumulative)))] <- NA
  ff <- fit_lp(d, vcov_type); fit <- ff$fit; V <- ff$V; d <- ff$d
  b <- unname(coef(fit)["shock_t"]); se <- unname(sqrt(V["shock_t", "shock_t"]))
  data.frame(outcome = outcome, avg = b, se = se, t = b / se, p = 2 * pnorm(-abs(b / se)),
             nobs = nrow(d), k = length(coef(fit)))
}

# Replicates Sophie's original estimator: dynlm-style y_{t+h} on shock_t, shock lags 1..4
# and lags 1..4 of controls, HC3 SEs, horizons 1..H, non-cumulative.
lp_sophie <- function(data, outcome, lagvars, H = 20, p = 4) {
  lp_la(data, outcome, shock = "cpu", lagvars = lagvars, p = p, H = H, h_min = 1,
        cumulative = FALSE, vcov_type = "HC3")
}

# Share of horizons (in a range) where the 90% / 68% band excludes zero, and the sign
sig_summary <- function(res, hs = 0:6) {
  r <- res[res$h %in% hs, ]
  data.frame(
    min_beta   = min(r$beta), h_at_min = r$h[which.min(r$beta)],
    n_sig90_neg = sum(r$hi90 < 0), n_sig90_pos = sum(r$lo90 > 0),
    n_sig68_neg = sum(r$hi68 < 0), n_sig68_pos = sum(r$lo68 > 0),
    sig90_h = paste(r$h[r$hi90 < 0 | r$lo90 > 0], collapse = ","),
    min_nobs = min(r$nobs), max_k = max(r$k)
  )
}
