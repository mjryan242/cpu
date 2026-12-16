# 02_replicate.R
# (1) Cross-check lp_la() against dynlm at one horizon.
# (2) Reproduce Sophie's original specifications (4 lags, HC3, h = 1..20) so the
#     rebuilt panel and estimator are validated against the thesis figures.

suppressMessages({ library(dynlm); library(sandwich) })
source(file.path("R", "lp_functions.R"))
source(file.path("R", "plot_functions.R"))

panel <- read.csv(file.path("data", "panel.csv"))

# ---- (1) dynlm cross-check (Sophie's ANZ investment-intentions spec, h = 3) ----------
dts <- ts(panel[, setdiff(names(panel), c("quarter", "year", "qtr"))], start = c(2000, 1), frequency = 4)
eq <- dynlm(L(ag_invint, -3) ~ L(cpu, 0:4) + L(ag_invint, 1:4) + L(inv, 1:4) + L(gdp, 1:4) +
              L(infl, 1:4) + L(unemp, 1:4) + L(ocr, 1:4), data = dts)
b_dynlm  <- unname(coef(eq)[2]); se_dynlm <- unname(sqrt(diag(vcovHC(eq, type = "HC3")))[2])
mine <- lp_sophie(panel, "ag_invint", c("ag_invint", "inv", "gdp", "infl", "unemp", "ocr"), H = 3)
mine3 <- mine[mine$h == 3, ]
cat(sprintf("dynlm  h=3: beta=%.6f se=%.6f\nlp_la  h=3: beta=%.6f se=%.6f\n",
            b_dynlm, se_dynlm, mine3$beta, mine3$se))
stopifnot(abs(b_dynlm - mine3$beta) < 1e-8, abs(se_dynlm - mine3$se) < 1e-8)
cat("Cross-check passed.\n\n")

# ---- (2) Sophie's original specifications ---------------------------------------------
macro_ctrl <- c("cpu", "gdp", "inv", "infl", "unemp", "ocr")
orig <- list(
  inv         = lp_sophie(panel, "inv",         macro_ctrl),
  gdp         = lp_sophie(panel, "gdp",         macro_ctrl),
  aff         = lp_sophie(panel, "aff",         c("aff", "inv", "infl", "unemp", "ocr")),
  aglend      = lp_sophie(panel, "aglend",      c("aglend", macro_ctrl)),
  ag_conf     = lp_sophie(panel, "ag_conf",     c("ag_conf", "inv", "gdp", "cpi_level", "unemp", "ocr")),
  ag_activity = lp_sophie(panel, "ag_activity", c("ag_activity", "inv", "gdp", "infl", "unemp", "ocr")),
  ag_invint   = lp_sophie(panel, "ag_invint",   c("ag_invint", "inv", "gdp", "infl", "unemp", "ocr")),
  ag_export   = lp_sophie(panel, "ag_export",   c("ag_export", "inv", "gdp", "infl", "unemp", "ocr"))
)

tab <- do.call(rbind, lapply(names(orig), function(n) {
  r <- orig[[n]]; data.frame(series = n, t(setNames(round(r$beta[1:8], 2), paste0("h", 1:8))))
}))
print(tab, row.names = FALSE)
write.csv(do.call(rbind, Map(cbind, orig, series = names(orig))),
          file.path("output", "tables", "replication_sophie_spec.csv"), row.names = FALSE)

labs <- c(inv = "Private investment growth (%)", gdp = "Real GDP growth (%)",
          aff = "AFF output growth (%)", aglend = "Ag lending growth (%)",
          ag_conf = "Ag business confidence", ag_activity = "Ag own-activity",
          ag_invint = "Ag investment intentions", ag_export = "Ag export intentions")
save_panel(lapply(names(orig), function(n) plot_irf(orig[[n]], labs[n])),
           file.path("output", "figures", "replication_sophie_spec.png"), ncol = 2, height = 11,
           caption = "Replication of thesis specification: 4 lags, HC3, h = 1..20. Bands: 90% (light) and 68% (dark).")
saveRDS(orig, file.path("output", "replication_results.rds"))
