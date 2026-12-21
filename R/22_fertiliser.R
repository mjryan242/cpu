# 22_fertiliser.R
# Fertiliser imports (finished fertiliser + phosphate rock), seasonally adjusted, and the response to a CPU shock.
#   Source: Stats NZ Harmonised Trade - Imports (TIM002C), value for duty, all countries, quarterly, 1998Q3-2026Q3, in two
#     downloads (1998Q3-2002Q4, 2003Q1-2026Q3), converted with R/html_table_to_csv.py.
#   Products: Fertilizers (HS chapter 31) + natural calcium phosphates, i.e. phosphate rock (HS 2510), which is the raw
#     material for superphosphate made in New Zealand and is not in chapter 31.
#   Seasonal adjustment: robust STL on the log of the total, as in 21_farm_machinery.R. The total is adjusted rather than
#     the parts because rock arrives in a few large shipments and is close to zero in some quarters.
#   Deflator: Stats NZ farm expense price index, fertiliser, lime and seeds (from data/farm_invest.csv).
#   LP: as 16_paper_figs.R. Outcome = cumulative % change in the deflated level.

source(file.path("R", "lp_functions.R"))
source(file.path("R", "plot_functions.R"))

rd_hs <- function(f) {
  r <- read.csv(file.path("data", "raw_new", f), header = FALSE, colClasses = "character"); nc <- ncol(r)
  k <- grepl("^\\d{4}Q\\d$", r[, 1])
  stopifnot(all(unlist(r[4, 1:(nc - 1)]) == "Value for duty"))
  list(country = unname(unlist(r[2, 2:nc])), prod = unname(unlist(r[3, 1:(nc - 1)])), q = sub("Q", " Q", r[k, 1]),
       X = sapply(2:nc, function(j) as.numeric(gsub(",", "", r[k, j]))) / 1e6)
}
a <- rd_hs("statsnz_hs_imports_fert_rock_1998Q3_2002Q4.csv"); b <- rd_hs("statsnz_hs_imports_fert_rock_2003Q1_2026Q3.csv")
stopifnot(identical(a$country, b$country), identical(a$prod, b$prod), length(unique(a$prod)) == 2)
X <- rbind(a$X, b$X); isf <- a$prod == "Fertilizers"
ft <- data.frame(quarter = c(a$q, b$q), fert31 = rowSums(X[, isf]), rock = rowSums(X[, !isf]))
stopifnot(!anyNA(X), sum(isf) == 256, all(diff(as.numeric(substr(ft$quarter, 1, 4)) * 4 + as.numeric(substr(ft$quarter, 7, 7))) == 1))
ft$fert <- ft$fert31 + ft$rock
sa <- function(x) { y <- ts(log(x), start = c(1998, 3), frequency = 4)
  exp(as.numeric(y - stl(y, s.window = 11, robust = TRUE)$time.series[, "seasonal"])) }
ft$fert_sa <- sa(ft$fert); ft$fert31_sa <- sa(ft$fert31)
fi <- read.csv(file.path("data", "farm_invest.csv"))
ft$p_fert <- fi$fpi_fls[match(ft$quarter, fi$quarter)]        # from 1999 Q1
write.csv(ft, file.path("data", "fertiliser_imports.csv"), row.names = FALSE)

g  <- function(x) c(NA, 100 * diff(log(x)))
w  <- ft$quarter >= "2000 Q1" & ft$quarter <= "2025 Q4"
qf <- factor(substr(ft$quarter, 7, 7)); ftest <- function(x) anova(lm(g(x) ~ qf))[1, 5]
cat(sprintf("Phosphate rock share %.1f%%; seasonality F-test p: %.1e -> %.2f; sd of real q/q growth %.1f -> %.1f\n",
            100 * sum(ft$rock[w]) / sum(ft$fert[w]), ftest(ft$fert), ftest(ft$fert_sa),
            sd((g(ft$fert) - g(ft$p_fert))[w]), sd((g(ft$fert_sa) - g(ft$p_fert))[w])))
for (k in list(isf, !isf)) { s <- colSums(X[w, k]); names(s) <- a$country[k]; s <- sort(100 * s / sum(s), decreasing = TRUE)[1:6]
  cat("  ", paste(sprintf("%s %.0f%%", names(s), s), collapse = "; "), "\n") }

pb <- read.csv(file.path("data", "panel_b.csv")); pb <- pb[order(pb$year, pb$qtr), ]
at <- function(x) x[match(pb$quarter, ft$quarter)]
gp <- g(ft$p_fert)
pb$f_main <- at(g(ft$fert_sa) - gp);  pb$f_nsa <- at(g(ft$fert) - gp);  pb$f_31 <- at(g(ft$fert31_sa) - gp)
pb$f_nom  <- at(g(ft$fert_sa));       pb$f_cpi <- pb$f_nom - pb$infl
pb$f_old  <- (g(fi$fert_cif) - g(fi$fpi_fls))[match(pb$quarter, fi$quarter)]
for (k in 2:4) pb[[paste0("q", k)]] <- as.numeric(pb$qtr == k)
seas  <- c("q2", "q3", "q4")
ctrlB <- c("epu", "dairy_w", "gdp", "infl", "ocr")
versions <- c(`Full sample, no COVID control` = FALSE, `Baseline: COVID dummy at outcome date` = TRUE)
specs <- list(headline          = list(v = "f_main"),
              `quarter dummies` = list(v = "f_nsa", exog = seas),
              `chapter 31 only` = list(v = "f_31"),
              `nominal`         = list(v = "f_nom"),
              `CPI`             = list(v = "f_cpi"),
              `CPU last`        = list(v = "f_main", contemp = c(ctrlB, "drought")),
              `previous series` = list(v = "f_old", exog = seas))
run <- function(s, cv, f, ...) f(pb, s$v, "cpu", lagvars = c(ctrlB, s$v, "drought"), p = 5, cumulative = TRUE,
  contemp = if (is.null(s$contemp)) "drought" else s$contemp, exog = s$exog, outcome_exog = if (cv) "covid" else NULL, ...)
IF <- lapply(specs, function(s) lapply(versions, function(cv) run(s, cv, lp_la, H = 12)))
PF <- do.call(rbind, lapply(names(specs), function(n) do.call(rbind, lapply(names(versions), function(v)
  do.call(rbind, lapply(c(2, 6), function(h0) cbind(spec = n, version = v, hs = sprintf("h%d-%d", h0, h0 + 3),
    run(specs[[n]], versions[[v]], lp_pooled, hs = h0:(h0 + 3)))))))))
rd <- function(x, k) { i <- sapply(x, is.numeric); x[i] <- lapply(x[i], round, k); x }
tab <- do.call(rbind, lapply(names(IF), function(n) do.call(rbind, lapply(names(versions), function(v)
  cbind(spec = n, version = v, IF[[n]][[v]][, c("h", "beta", "se", "lo90", "hi90", "lo68", "hi68", "nobs")])))))
write.csv(rd(tab, 2), file.path("output", "tables", "E_fertiliser_irfs.csv"), row.names = FALSE)
write.csv(rd(PF, 3),  file.path("output", "tables", "E_fertiliser_pooled.csv"), row.names = FALSE)
for (v in names(versions)) { cat("\n", v, "\n"); print(rd(IF$headline[[v]], 1), row.names = FALSE) }
cat("\nAll specifications:\n")
for (n in names(IF)) for (v in names(versions)) { x <- IF[[n]][[v]]; p <- PF[PF$spec == n & PF$version == v, ]
  cat(sprintf("%-16s %-11s min %6.1f h%-2d max %5.1f h%-2d | 90%%: %-7s | 68%%: %-10s | h2-5 %6.1f (p %.2f) h6-9 %6.1f (p %.2f)\n", n, substr(v, 1, 11),
    min(x$beta), x$h[which.min(x$beta)], max(x$beta), x$h[which.max(x$beta)], paste(x$h[x$hi90 < 0 | x$lo90 > 0], collapse = ","),
    paste(x$h[x$hi68 < 0 | x$lo68 > 0], collapse = ","), p$avg[1], p$p[1], p$avg[2], p$p[2])) }

yl <- range(unlist(lapply(IF$headline, function(x) c(x$lo90, x$hi90))))
irf <- Map(function(x, v) plot_irf(x, v, "% change in level") + coord_cartesian(ylim = yl), IF$headline, names(versions))
ft$t <- as.numeric(substr(ft$quarter, 1, 4)) + (as.numeric(substr(ft$quarter, 7, 7)) - 1) / 4
ser <- ggplot(ft, aes(t)) + geom_line(aes(y = fert, colour = "Unadjusted"), linewidth = 0.4) +
  geom_line(aes(y = fert_sa, colour = "Seasonally adjusted"), linewidth = 0.9) +
  scale_colour_manual(values = c(Unadjusted = "grey65", `Seasonally adjusted` = "black")) +
  labs(title = "Fertiliser and phosphate rock imports, value for duty", x = NULL, y = "NZ$ million per quarter", colour = NULL) +
  theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(), legend.position = "bottom",
                                   plot.title = element_text(size = 10, face = "bold"))
ggsave(file.path("output", "figures", "fig_E_fertiliser.png"), ser / (irf[[1]] | irf[[2]]) + plot_layout(heights = c(1, 1.2)),
       width = 9, height = 7.5, dpi = 200)
