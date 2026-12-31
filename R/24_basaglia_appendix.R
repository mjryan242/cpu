# 24_basaglia_appendix.R
# Appendix versions of Figures 2-6 with the NZ climate policy uncertainty series of Basaglia et al. (2025) in place
# of our own index:
#   fig_A_bas_epu.png        Figure 2: index vs EPU
#   fig_A_bas_surveys.png    Figure 3: agricultural expectations
#   fig_A_bas_gdp.png        Figure 4: agriculture, food & beverage manufacturing and total GDP
#   fig_A_bas_twi.png        Figure 5: trade-weighted exchange rate
#   fig_A_bas_invest.png     Figure 6: farm building consents, machinery and fertiliser imports
# Everything except the index is unchanged: same sample, controls, lags, COVID dummy, drought index and HC3 errors.
# The index is the quarterly average of the monthly series, standardised over 2000Q1-2025Q4 like ours.
# CHECK: the same code is run with our own index and must reproduce the saved results behind Figures 3-6.
# Needs output of 04_phaseB.R, 12_twi.R, 16_paper_figs.R, 21_farm_machinery.R and 22_fertiliser.R.

source(file.path("R", "lp_functions.R"))
source(file.path("R", "plot_functions.R"))
suppressMessages(library(readxl))
z <- function(x) (x - mean(x)) / sd(x)
g <- function(x) c(NA, 100 * diff(log(x)))
qlab <- function(y, q) sprintf("%d Q%d", y, q)

# ---- panel: outcomes built as in 16_paper_figs.R and 12_twi.R ---------------------------------
pb <- read.csv(file.path("data", "panel_b.csv"))
fi <- read.csv(file.path("data", "farm_invest.csv"))
stopifnot(fi$quarter[1] == "1999 Q1")
sa <- function(x) { y <- ts(log(x), start = c(1999, 1), frequency = 4)
  exp(as.numeric(y - stl(y, s.window = 11, robust = TRUE)$time.series[, "seasonal"])) }
at <- function(v, q) v[match(pb$quarter, q)]
pb$fb_floor <- at(g(sa(fi$fb_floor_new)), fi$quarter)
pb$fb_n     <- at(g(sa(fi$fb_n_new)), fi$quarter)
fm <- read.csv(file.path("data", "farm_machinery.csv"))
pb$mach     <- at(g(fm$mach_sa) - g(fm$p_defl), fm$quarter)
ft <- read.csv(file.path("data", "fertiliser_imports.csv"))
pb$fert_vol <- at(g(ft$fert_sa) - g(ft$p_fert), ft$quarter)
go <- read.csv(file.path("..", "final", "GDP_P.csv"), check.names = FALSE); names(go) <- c("q", "lvl")
pb$gdp_p    <- at(g(as.numeric(gsub(",", "", go$lvl))), sub("Q", " Q", go$q))
tw <- as.data.frame(read_excel(file.path("data", "raw_new", "rbnz_hb1_monthly.xlsx"), sheet = "Data",
                               col_names = FALSE, .name_repair = "minimal"))
stopifnot(tw[5, 2] == "EXRT.MS41.NZB17")
tw <- data.frame(date = as.Date(as.numeric(tw[-(1:5), 1]), origin = "1899-12-30"), x = as.numeric(tw[-(1:5), 2]))
tw <- tw[!is.na(tw$x), ]; tw$y <- as.integer(format(tw$date, "%Y")); tw$q <- (as.integer(format(tw$date, "%m")) - 1) %/% 3 + 1
tq <- aggregate(x ~ y + q, tw, mean); tq$n <- aggregate(x ~ y + q, tw, length)$x; tq <- tq[order(tq$y, tq$q), ]
tq$g <- g(tq$x); tq$g[tq$n < 3] <- NA
pb$twi <- at(tq$g, qlab(tq$y, tq$q))

b <- read.csv(file.path("data", "raw_new", "basaglia_cpu_nz_monthly.csv"))
b <- b[grepl("^[0-9]{4}m[0-9]+$", b$monthly), ]
b$y <- as.integer(sub("m.*", "", b$monthly)); b$q <- (as.integer(sub(".*m", "", b$monthly)) - 1) %/% 3 + 1
b <- b[b$y >= 2000 & b$y <= 2025, ]; stopifnot(nrow(b) == 312, !anyNA(b$CPU_NZ))
bq <- aggregate(CPU_NZ ~ y + q, b, mean)
pb <- pb[order(pb$year, pb$qtr), ]
pb$cpu_bas <- z(bq$CPU_NZ)[match(pb$quarter, qlab(bq$y, bq$q))]
stopifnot(identical(is.na(pb$cpu), is.na(pb$cpu_bas)), sum(!is.na(pb$cpu)) == 104)

# ---- local projections ------------------------------------------------------------------------
ctrlB    <- c("epu", "dairy_w", "gdp", "infl", "ocr")
survey   <- c("ag_invint", "ag_activity", "ag_export")
outs     <- c(survey, "gdp_ag", "gdp_foodbev", "gdp_p", "twi", "fb_floor", "fb_n", "mach", "fert_vol")
versions <- c(`Full sample, no COVID control` = FALSE, `Baseline: COVID dummy at outcome date` = TRUE)
est <- function(f, s, shock, cv, ...) f(pb, s, shock, lagvars = c(ctrlB, s, "drought"), p = 5,
  cumulative = !(s %in% survey), contemp = "drought", outcome_exog = if (cv) "covid" else NULL, ...)
run_all <- function(shock) setNames(lapply(outs, function(s) lapply(versions, function(cv) est(lp_la, s, shock, cv, H = 12))), outs)
own <- run_all("cpu"); bas <- run_all("cpu_bas")

# check against the saved results behind the paper's figures (rounded to 2 dp there)
old <- rbind(read.csv(file.path("output", "tables", "paper_fig_irfs.csv")),
             cbind(series = "twi", read.csv(file.path("output", "tables", "B_twi_response_irfs.csv"))))
gap <- max(unlist(lapply(outs, function(s) lapply(names(versions), function(v) {
  o <- old[old$series == s & old$version == v, ]; stopifnot(nrow(o) == 13)
  abs(as.matrix(own[[s]][[v]][, c("beta", "lo90", "hi90")]) - as.matrix(o[, c("beta", "lo90", "hi90")])) }))))
cat(sprintf("Check: largest difference from the saved paper results, own index = %.4f\n", gap)); stopifnot(gap < 0.0051)

# ---- Figures 3-6 ----------------------------------------------------------------------------------
labs <- c(ag_invint = "Ag investment intentions (net %)", ag_activity = "Ag own-activity expectations (net %)",
          ag_export = "Ag export intentions (net %)", gdp_ag = "Agriculture GDP (% level)",
          gdp_foodbev = "Food & beverage manufacturing GDP (% level)", gdp_p = "Real GDP (% level)",
          twi = "NZD trade-weighted index (% level)",
          fb_floor = "Farm building consents, floor area (% level)", fb_n = "Farm building consents, number (% level)",
          mach = "Farm machinery imports, real (% level)", fert_vol = "Fertiliser imports, real (% level)")
pair <- function(s) {
  yl <- range(unlist(lapply(bas[[s]], function(r) c(r$lo90, r$hi90))))
  Map(function(r, nm) plot_irf(r, sprintf("%s\n%s", labs[s], nm)) + coord_cartesian(ylim = yl), bas[[s]], names(versions))
}
figs <- list(fig_A_bas_surveys = survey, fig_A_bas_gdp = c("gdp_ag", "gdp_foodbev", "gdp_p"), fig_A_bas_twi = "twi",
             fig_A_bas_invest = c("fb_floor", "fb_n", "mach", "fert_vol"))
for (f in names(figs)) for (d in c("output", "paper"))
  suppressMessages(save_panel(unlist(lapply(figs[[f]], pair), recursive = FALSE), file.path(d, "figures", paste0(f, ".png")),
                              ncol = 2, width = 9, height = if (f == "fig_A_bas_twi") 3.6 else 3.2 * length(figs[[f]])))

# ---- Figure 2: index vs EPU -------------------------------------------------------------------------
d <- pb[!is.na(pb$cpu), ]; d$date <- d$year + (d$qtr - 0.5) / 4; d$epu_z <- z(d$epu_raw)
cat(sprintf("Basaglia index vs EPU: levels %.2f, quarterly changes %.2f\n", cor(d$cpu_bas, d$epu_z), cor(diff(d$cpu_bas), diff(d$epu_z))))
nm2 <- c("Climate policy uncertainty (Basaglia et al., 2025)", "Economic policy uncertainty (EPU)")
long <- data.frame(date = rep(d$date, 2), value = c(d$cpu_bas, d$epu_z), series = factor(rep(nm2, each = nrow(d)), levels = nm2))
ev <- data.frame(date = c(2008.70, 2019.85, 2020.25, 2022.38),
                 label = c("ETS Act 2008", "Zero Carbon Act", "COVID-19", "First ERP; HWEN pricing"))
ytop <- max(long$value) + 0.6; ev$y <- ytop - c(0, 0, 0.45, 0.9)
p <- ggplot(long, aes(date, value, colour = series, linetype = series)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") +
  geom_vline(data = ev, aes(xintercept = date), linetype = "dotted", linewidth = 0.3, colour = "grey45", inherit.aes = FALSE) +
  geom_label(data = ev, aes(date, y, label = label), size = 2.5, colour = "grey20", linewidth = 0, fill = "white",
             alpha = 0.85, label.padding = unit(0.12, "lines"), inherit.aes = FALSE) +
  geom_line(linewidth = 0.6) +
  scale_colour_manual(values = setNames(c("#00857a", "#f47230"), nm2), name = NULL) +
  scale_linetype_manual(values = setNames(c("solid", "22"), nm2), name = NULL) +
  scale_x_continuous(breaks = seq(2000, 2026, 2), expand = c(0.01, 0)) +
  coord_cartesian(ylim = c(min(long$value) - 0.2, ytop + 0.2)) +
  labs(x = NULL, y = "Standard deviations from 2000-2025 mean") + theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "grey92"), legend.position = "bottom", legend.key.width = unit(1.6, "lines"))
for (f in c("output", "paper")) ggsave(file.path(f, "figures", "fig_A_bas_epu.png"), p, width = 9, height = 4.2, dpi = 300)

# ---- tables and printed comparison --------------------------------------------------------------------
sig <- function(r) sprintf("min %6.1f h%-2d max %5.1f h%-2d sig90- %-9s sig90+ %-6s sig68- %-18s sig68+ %s", min(r$beta),
  r$h[which.min(r$beta)], max(r$beta), r$h[which.max(r$beta)], paste(r$h[r$hi90 < 0], collapse = ","),
  paste(r$h[r$lo90 > 0], collapse = ","), paste(r$h[r$hi68 < 0], collapse = ","), paste(r$h[r$lo68 > 0], collapse = ","))
R2 <- list(`This paper` = own, `Basaglia et al.` = bas); sh <- c(`This paper` = "cpu", `Basaglia et al.` = "cpu_bas")
tab <- do.call(rbind, lapply(names(R2), function(i) do.call(rbind, lapply(outs, function(s) do.call(rbind, lapply(names(versions),
  function(v) cbind(index = i, series = s, version = v, R2[[i]][[s]][[v]][, c("h","beta","se","lo90","hi90","lo68","hi68","nobs")])))))))
num <- sapply(tab, is.numeric); tab[num] <- lapply(tab[num], round, 2)
write.csv(tab, file.path("output", "tables", "A_basaglia_irfs.csv"), row.names = FALSE)
for (s in outs) for (v in names(versions)) for (i in names(R2)) cat(sprintf("%-11s %-8s %-15s %s\n", s, substr(v, 1, 8), i, sig(R2[[i]][[s]][[v]])))
P <- do.call(rbind, lapply(names(sh), function(i) do.call(rbind, lapply(outs, function(s) do.call(rbind, lapply(names(versions),
  function(v) do.call(rbind, lapply(list(2:5, 6:9), function(hs) cbind(index = i, version = v, hs = sprintf("h%d-%d", hs[1], hs[4]),
    est(lp_pooled, s, sh[[i]], versions[[v]], hs = hs)))))))))) 
P[c("avg", "se", "t", "p")] <- lapply(P[c("avg", "se", "t", "p")], round, 3)
write.csv(P, file.path("output", "tables", "A_basaglia_pooled.csv"), row.names = FALSE)
cat("\n=== Pooled ===\n")
W <- merge(P[P$index == "This paper", c("outcome","version","hs","avg","t")], P[P$index != "This paper", c("outcome","version","hs","avg","t")],
           by = c("outcome","version","hs"), suffixes = c("_own", "_bas")); W$version <- substr(W$version, 1, 8); print(W, row.names = FALSE)
for (x in c("cpu", "cpu_bas")) { f <- lm(y ~ ., cbind(y = pb[[x]], build_X(pb, x, c(x, ctrlB, "drought"), 5, "drought", "covid")[-1]))
  cat(sprintf("SD of innovation in %s (own lags + controls): %.2f\n", x, sigma(f))) }
