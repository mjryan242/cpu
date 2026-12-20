# 17_gdp_sector_decomp.R
# Which industries drive the positive impact response of total real GDP to a CPU shock (Figure 3)?
#   (1) Baseline LP (cumulative % level, h = 0..4) for each of the 30 Stats NZ GDP(P) industries in sector_gdp.csv.
#   (2) Approximate each industry's weight in total GDP growth: the file has growth rates only (no levels), so the
#       weights are the coefficients from regressing total GDP growth on the 30 industry growth rates (no intercept).
#       Chain-volume aggregation makes total growth close to a share-weighted sum of industry growth, so these
#       recover approximate volume shares; GDP(P) also includes taxes on products, so they sum to less than 1.
#   (3) Contribution of industry i at horizon h = weight_i x response_i(h), in percentage points of total GDP.
# Baseline system: lag-augmented LP, p = 5, HC3; W = [CPU, EPU, dairy, GDP, inflation, OCR, own]; drought contemp +
# lags; CPU ordered first; COVID dummy at the outcome date.

source(file.path("R", "lp_functions.R"))
suppressMessages(library(sandwich))
pb <- read.csv(file.path("data", "panel_b.csv"))
sg <- read.csv(file.path("..", "final", "sector_gdp.csv"), check.names = FALSE)
inds <- setdiff(names(sg), "quarter")
names(sg)[-1] <- paste0("s_", inds)
pb <- merge(pb[, setdiff(names(pb), c("gdp_ag", "gdp_forestry", "gdp_fish", "gdp_foodbev"))], sg, by = "quarter", all.x = TRUE)
pb <- pb[order(pb$year, pb$qtr), ]
sv <- paste0("s_", inds)
ctrlB <- c("epu", "dairy_w", "gdp", "infl", "ocr")

# ---- (2) implied weights ----------------------------------------------------------------
wd <- pb[!is.na(pb$cpu) & complete.cases(pb[, c("gdp", sv)]), c("gdp", sv)]
wfit <- lm(reformulate(sv, "gdp", intercept = FALSE), wd)
w <- coef(wfit)
cat(sprintf("Weights regression: %d quarters, R2 = %.4f, sum of weights = %.3f, resid sd = %.3f pp\n",
            nrow(wd), summary(wfit)$r.squared, sum(w), sd(resid(wfit))))

# ---- (1) industry responses ---------------------------------------------------------------
H <- 4
res <- lapply(sv, function(s) lp_la(pb, s, "cpu", lagvars = c(ctrlB, s, "drought"), p = 5, H = H, cumulative = TRUE,
                                    contemp = "drought", outcome_exog = "covid"))
names(res) <- inds
tot <- lp_la(pb, "gdp", "cpu", lagvars = c(ctrlB, "gdp", "drought"), p = 5, H = H, cumulative = TRUE,
             contemp = "drought", outcome_exog = "covid")

tab <- do.call(rbind, lapply(inds, function(i) { r <- res[[i]]; wi <- w[paste0("s_", i)]
  data.frame(industry = sub("^gdp_", "", i), weight = wi, b0 = r$beta[1], t0 = r$beta[1] / r$se[1],
             b1 = r$beta[2], t1 = r$beta[2] / r$se[2], b3 = r$beta[4], t3 = r$beta[4] / r$se[4],
             contrib0 = wi * r$beta[1], contrib1 = wi * r$beta[2], contrib3 = wi * r$beta[4]) }))
tab <- tab[order(-tab$contrib0), ]
num <- sapply(tab, is.numeric); tab[num] <- lapply(tab[num], round, 3)
write.csv(tab, file.path("output", "tables", "gdp_sector_decomp.csv"), row.names = FALSE)

options(width = 200)
cat(sprintf("\nTotal GDP response (cum %%): h0 %.2f (t %.2f), h1 %.2f (t %.2f), h3 %.2f (t %.2f)\n",
            tot$beta[1], tot$beta[1] / tot$se[1], tot$beta[2], tot$beta[2] / tot$se[2], tot$beta[4], tot$beta[4] / tot$se[4]))
cat(sprintf("Sum of weighted industry responses: h0 %.2f, h1 %.2f, h3 %.2f\n",
            sum(tab$contrib0), sum(tab$contrib1), sum(tab$contrib3)))
cat("\n=== Industries ranked by contribution at h0 (pp of total GDP) ===\n")
print(tab, row.names = FALSE)

# ---- sensitivity: non-negative weights (drop negative-coefficient industries and refit until all >= 0) ----
keep <- sv
repeat { f <- lm(reformulate(keep, "gdp", intercept = FALSE), wd); cf <- coef(f)
  if (all(cf >= 0)) break; keep <- setdiff(keep, names(cf)[which.min(cf)]) }
w_nn <- setNames(rep(0, length(sv)), sv); w_nn[names(cf)] <- cf
c0_nn <- sapply(inds, function(i) w_nn[paste0("s_", i)] * res[[i]]$beta[1])
cat(sprintf("\nNon-negative weights: %d industries kept, R2 = %.4f, sum = %.3f; weighted h0 sum = %.2f\n",
            length(keep), summary(f)$r.squared, sum(cf), sum(c0_nn)))
nn <- data.frame(industry = sub("^gdp_", "", inds), weight_nn = round(w_nn, 3), contrib0_nn = round(c0_nn, 3))
print(head(nn[order(-nn$contrib0_nn), ], 8), row.names = FALSE)
cat(sprintf("\nIndustries with a positive h0 point estimate: %d of %d; |t| > 1.645 at h0: %d\n",
            sum(tab$b0 > 0), nrow(tab), sum(abs(tab$t0) > 1.645)))
