# 21_farm_machinery.R
# One measure of farm machinery imports, seasonally adjusted, and its response to a CPU shock.
#   Source: Stats NZ Harmonised Trade - Imports (TIM002C), value for duty, quarterly, 1998Q3-2026Q3
#     (data/raw_new/statsnz_hs_imports_farm_machinery.csv, converted with R/html_table_to_csv.py).
#   Products (10): soil preparation machinery (8432); single-axle tractors; other tractors (one code to 2016, five
#     engine-power codes from 2017); harvesting/mowing/sorting machinery (8433, includes lawn mowers); milking
#     machines. Road tractors for semi-trailers and track-laying tractors are excluded.
#   Countries: OECD + ASEAN + GCC + China + India (mutually disjoint).
#   Seasonal adjustment: robust STL on the log of the total (X-13 is not installed). STL is two-sided, so the
#     unadjusted series with quarter dummies is run as a check.
#   Deflator: Stats NZ capital goods price index, agricultural or forestry machinery (CEP014AA, base 2022Q3 = 1000),
#     1996Q4 onwards. Up to 2022Q3 it is the discontinued CEP008AA series rebased (checked below).
#     The import price index for machinery and plant (BEC 41) is not used: it falls by about 65% from 1999 to 2022,
#     against a 43% rise for farm machinery (presumably quality-adjusted computer prices).
#   LP: as 16_paper_figs.R. Outcome = cumulative % change in the deflated level.

source(file.path("R", "lp_functions.R"))
source(file.path("R", "plot_functions.R"))

r  <- read.csv(file.path("data", "raw_new", "statsnz_hs_imports_farm_machinery.csv"), header = FALSE, colClasses = "character")
nc <- ncol(r)
grp <- unlist(r[2, 2:nc]); prod <- unlist(r[3, 1:(nc - 1)]); meas <- unlist(r[4, 1:(nc - 1)])   # rows 3-4 lack the stub cell
stopifnot(all(meas == "Value for duty"), length(unique(grp)) == 5, length(unique(prod)) == 10)
d <- r[grepl("^\\d{4}Q\\d$", r[, 1]), ]
X <- sapply(2:nc, function(j) as.numeric(gsub(",", "", d[, j]))) / 1e6
stopifnot(!anyNA(X))
part <- ifelse(grepl("soil preparation", prod), "soil", ifelse(grepl("^Tractors", prod), "trac",
        ifelse(grepl("^Harvesting", prod), "harvest", ifelse(grepl("^Milking", prod), "milking", NA))))
stopifnot(!anyNA(part))
fm <- data.frame(quarter = sub("Q", " Q", d[, 1]), sapply(c("soil", "trac", "harvest", "milking"),
                 function(p) rowSums(X[, part == p, drop = FALSE])))
fm$mach      <- rowSums(X)                       # headline: everything in the download
fm$mach_noh  <- fm$mach - fm$harvest             # excluding heading 8433 (contains lawn mowers)
stopifnot(all(diff(as.numeric(substr(fm$quarter, 1, 4)) * 4 + as.numeric(substr(fm$quarter, 7, 7))) == 1))

sa <- function(x, sw = 11) {                     # multiplicative adjustment: STL on logs
  y <- ts(log(x), start = c(1998, 3), frequency = 4)
  exp(as.numeric(y - stl(y, s.window = sw, robust = TRUE)$time.series[, "seasonal"]))
}
for (v in c("mach", "mach_noh", "trac", "soil", "harvest")) fm[[paste0(v, "_sa")]] <- sa(fm[[v]])
fm$mach_sap <- sa(fm$mach, "periodic")           # constant seasonal pattern

g  <- function(x) c(NA, 100 * diff(log(x)))
rd_idx <- function(f, label) {                   # one column of an Infoshare index table, matched to fm$quarter
  r <- read.csv(file.path("data", "raw_new", f), header = FALSE, colClasses = "character")
  d <- r[grepl("^\\d{4}Q\\d$", r[, 1]), ]; hd <- r[seq_len(which(r[, 1] == d[1, 1])[1] - 1), ]
  j <- which(apply(hd, 2, function(x) any(startsWith(x, label)))); stopifnot(length(j) == 1)
  i <- which(startsWith(hd[, j], label)); stopifnot(length(i) == 1)
  if (hd[i, 1] != "") j <- j + 1                 # header row without the blank stub cell: shift right by one
  suppressWarnings(as.numeric(gsub(",", "", d[, j])))[match(fm$quarter, sub("Q", " Q", d[, 1]))]
}
fm$p_defl   <- rd_idx("statsnz_capital_goods_price_CEP564701.csv", "Agricultural or forestry machinery")
fm$p_agold  <- rd_idx("statsnz_capital_goods_price_CEP200701.csv", "Agriculture or forestry machinery")
fm$p_transp <- rd_idx("statsnz_import_price_OTP229101.csv", "Capital goods - transport equipment")
fm$p_bec41  <- rd_idx("statsnz_import_price_OTP229101.csv", "Capital goods - machinery and plant")
fm$p_ppiag  <- rd_idx("statsnz_ppi_inputs_PPI387701.csv", "Agriculture")
stopifnot(!anyNA(fm$p_defl), max(abs(g(fm$p_defl) - g(fm$p_agold)), na.rm = TRUE) < 1e-3)   # same series to 2022Q3
write.csv(fm, file.path("data", "farm_machinery.csv"), row.names = FALSE)

qf <- factor(substr(fm$quarter, 7, 7))
ftest <- function(x) anova(lm(g(x) ~ qf))[1, 5]
cat(sprintf("Seasonality F-test p: unadjusted %.1e, STL %.2f, periodic %.2f; q/q sd %.1f -> %.1f\n",
            ftest(fm$mach), ftest(fm$mach_sa), ftest(fm$mach_sap), sd(g(fm$mach), TRUE), sd(g(fm$mach_sa), TRUE)))
cat("Shares of the total, 2000-2025 (%):\n")
print(round(100 * colSums(fm[fm$quarter >= "2000 Q1" & fm$quarter <= "2025 Q4", c("trac", "harvest", "soil", "milking")]) /
              sum(fm$mach[fm$quarter >= "2000 Q1" & fm$quarter <= "2025 Q4"]), 1))

# coverage of the five country groups: all-country download, tractors and soil preparation machinery, 2024Q4-2026Q3
a  <- read.csv(file.path("data", "raw_new", "statsnz_hs_imports_tractors_soil_by_country.csv"), header = FALSE, colClasses = "character")
vd <- which(unlist(a[3, ]) == "Value for duty") + 1     # row 3 lacks the stub cell
ctry <- a[5:(nrow(a) - 1), 1]
val  <- rowSums(sapply(vd, function(j) as.numeric(gsub(",", "", a[5:(nrow(a) - 1), j]))))
oecd <- c("Australia", "Austria", "Belgium", "Canada", "Chile", "Colombia", "Costa Rica", "Czechia", "Denmark", "Estonia",
  "Finland", "France", "Germany", "Greece", "Hungary", "Iceland", "Ireland", "Israel", "Italy", "Japan", "Korea, Republic of",
  "Latvia", "Lithuania", "Luxembourg", "Mexico", "Netherlands", "New Zealand", "Norway", "Poland", "Portugal", "Slovakia",
  "Slovenia", "Spain", "Sweden", "Switzerland", "Turkiye", "United Kingdom", "United States of America")
rest <- c("Brunei Darussalam", "Burma", "Myanmar", "Cambodia", "Indonesia", "Laos", "Malaysia", "Philippines", "Singapore",
  "Thailand", "Viet Nam", "East Timor", "Timor-Leste", "Bahrain", "Kuwait", "Oman", "Qatar", "Saudi Arabia",
  "United Arab Emirates", "China, People's Republic of", "India")
stopifnot(length(vd) == 64, !anyNA(val), all(c(oecd, rest) %in% ctry))
cat(sprintf("Coverage of the five country groups, tractors + soil preparation, 2024Q4-2026Q3: %.1f%% of $%.0fm\n",
            100 * sum(val[ctry %in% c(oecd, rest)]) / sum(val), sum(val) / 1e6))

pb <- read.csv(file.path("data", "panel_b.csv"))
at <- function(x) x[match(pb$quarter, fm$quarter)]
for (v in grep("^p_|^quarter$", names(fm), value = TRUE, invert = TRUE)) pb[[paste0("m_", v)]] <- at(g(fm[[v]]) - g(fm$p_defl))
pb$m_nominal <- at(g(fm$mach_sa))
pb$m_cpi     <- pb$m_nominal - pb$infl
for (v in c("transp", "bec41", "ppiag")) pb[[paste0("m_d_", v)]] <- pb$m_nominal - at(g(fm[[paste0("p_", v)]]))
pb <- pb[order(pb$year, pb$qtr), ]
for (k in 2:4) pb[[paste0("q", k)]] <- as.numeric(pb$qtr == k)
seas  <- c("q2", "q3", "q4")
ctrlB <- c("epu", "dairy_w", "gdp", "infl", "ocr")
versions <- c(`Full sample, no COVID control` = FALSE, `Baseline: COVID dummy at outcome date` = TRUE)

specs <- list(headline            = list(v = "m_mach_sa"),
              `quarter dummies`   = list(v = "m_mach", exog = seas),
              `periodic STL`      = list(v = "m_mach_sap"),
              `nominal`           = list(v = "m_nominal"),
              `CPI`               = list(v = "m_cpi"),
              `BEC 521 transport` = list(v = "m_d_transp"),
              `BEC 41 machinery`  = list(v = "m_d_bec41"),
              `PPI ag inputs`     = list(v = "m_d_ppiag"),
              `CPU last`          = list(v = "m_mach_sa", contemp = c(ctrlB, "drought")),
              `excl. harvesting`  = list(v = "m_mach_noh_sa"),
              `tractors only`     = list(v = "m_trac_sa"),
              `soil prep only`    = list(v = "m_soil_sa"),
              `harvesting only`   = list(v = "m_harvest_sa"))
run <- function(s, cv, f, ...) f(pb, s$v, "cpu", lagvars = c(ctrlB, s$v, "drought"), p = 5, cumulative = TRUE,
  contemp = if (is.null(s$contemp)) "drought" else s$contemp, exog = s$exog, outcome_exog = if (cv) "covid" else NULL, ...)
I <- lapply(specs, function(s) lapply(versions, function(cv) run(s, cv, lp_la, H = 12)))
P <- do.call(rbind, lapply(names(specs), function(n) do.call(rbind, lapply(names(versions), function(w)
  do.call(rbind, lapply(c(2, 6), function(h0) cbind(spec = n, version = w, hs = sprintf("h%d-%d", h0, h0 + 3),
    run(specs[[n]], versions[[w]], lp_pooled, hs = h0:(h0 + 3)))))))))

tab <- do.call(rbind, lapply(names(I), function(n) do.call(rbind, lapply(names(versions), function(w)
  cbind(spec = n, version = w, I[[n]][[w]][, c("h", "beta", "se", "lo90", "hi90", "lo68", "hi68", "nobs")])))))
rd <- function(x, k) { i <- sapply(x, is.numeric); x[i] <- lapply(x[i], round, k); x }
write.csv(rd(tab, 2), file.path("output", "tables", "E_farm_machinery_irfs.csv"), row.names = FALSE)
write.csv(rd(P, 3),   file.path("output", "tables", "E_farm_machinery_pooled.csv"), row.names = FALSE)

cat("\nHeadline responses (cumulative % change, real, SA):\n")
for (w in names(versions)) { cat(w, "\n"); print(rd(I$headline[[w]], 2), row.names = FALSE) }
cat("\nAll specifications:\n")
for (n in names(I)) for (w in names(versions)) { x <- I[[n]][[w]]
  cat(sprintf("%-17s %-12s min %6.1f h%-2d max %5.1f h%-2d | 90%%: %-10s | 68%%: %s\n", n, substr(w, 1, 11), min(x$beta), x$h[which.min(x$beta)],
    max(x$beta), x$h[which.max(x$beta)], paste(x$h[x$hi90 < 0 | x$lo90 > 0], collapse = ","), paste(x$h[x$hi68 < 0 | x$lo68 > 0], collapse = ","))) }
cat("\nPooled averages:\n"); print(rd(P[, c("spec", "version", "hs", "avg", "se", "p", "nobs")], 3), row.names = FALSE)

yl <- range(unlist(lapply(I$headline, function(x) c(x$lo90, x$hi90))))
irf <- Map(function(x, w) plot_irf(x, w, "% change in level") + coord_cartesian(ylim = yl), I$headline, names(versions))
fm$t <- as.numeric(substr(fm$quarter, 1, 4)) + (as.numeric(substr(fm$quarter, 7, 7)) - 1) / 4
ser <- ggplot(fm, aes(t)) + geom_line(aes(y = mach, colour = "Unadjusted"), linewidth = 0.4) +
  geom_line(aes(y = mach_sa, colour = "Seasonally adjusted"), linewidth = 0.9) +
  scale_colour_manual(values = c(Unadjusted = "grey65", `Seasonally adjusted` = "black")) +
  labs(title = "Farm machinery imports, value for duty", x = NULL, y = "NZ$ million per quarter", colour = NULL) +
  theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(), legend.position = "bottom",
                                   plot.title = element_text(size = 10, face = "bold"))
ggsave(file.path("output", "figures", "fig_E_farm_machinery.png"), ser / (irf[[1]] | irf[[2]]) + plot_layout(heights = c(1, 1.2)),
       width = 9, height = 7.5, dpi = 200)
