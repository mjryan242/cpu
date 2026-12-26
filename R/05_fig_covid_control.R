# 05_fig_covid_control.R
# Full sample without a COVID control vs the baseline (COVID lockdown dummy at the outcome date),
# each with nested 90% / 68% bands. Drawn twice: CPU ordered first (headline) and CPU ordered last
# (robustness: contemporaneous EPU, dairy, GDP, inflation and OCR added as controls).
# Reads the Phase B results saved by 04_phaseB.R.

source(file.path("R", "plot_functions.R"))
res <- readRDS(file.path("output", "phaseB_results.rds"))

key  <- c("ag_invint", "ag_activity", "ag_export", "gdp_ag")
labs <- c(ag_invint = "Ag investment intentions (net %)", ag_activity = "Ag own-activity expectations (net %)",
          ag_export = "Ag export intentions (net %)", gdp_ag = "Agriculture GDP, cumulative (% level)",
          gdp_foodbev = "Food & beverage manufacturing GDP, cumulative (% level)")
ctl <- "controls: EPU, world dairy prices, GDP, inflation, OCR, drought"

orderings <- list(
  first = list(versions = c(`Full sample, no COVID control` = "Full sample, no COVID control",
                            `Baseline: COVID dummy at outcome date` = "B baseline"),
               suffix = "", order_txt = "CPU ordered first"),
  last  = list(versions = c(`Full sample, no COVID control` = "Full sample, no COVID control, CPU ordered last",
                            `Baseline: COVID dummy at outcome date` = "B CPU ordered last"),
               suffix = "_cpulast",
               order_txt = "CPU ordered last (contemporaneous EPU, dairy, GDP, inflation and OCR controlled for)"))

all_tab <- list()
for (o in names(orderings)) {
  versions <- orderings[[o]]$versions
  note <- sprintf(paste("Per 1-SD of the CPU index. Lag-augmented LP, p = 5, HC3; %s; %s.",
                        "Baseline adds the COVID lockdown dummy aligned with the outcome date. Dark band 68%%, light band 90%%."),
                  ctl, orderings[[o]]$order_txt)
  # one row per outcome, the two versions side by side on a common y-axis
  pair <- function(s) {
    rs <- lapply(versions, function(v) res[[v]][[s]])
    yl <- range(unlist(lapply(rs, function(r) c(r$lo90, r$hi90))))
    Map(function(r, nm) plot_irf(r, sprintf("%s\n%s", labs[s], nm)) + coord_cartesian(ylim = yl), rs, names(versions))
  }
  sfx <- orderings[[o]]$suffix
  save_panel(unlist(lapply(key, pair), recursive = FALSE),
             file.path("output", "figures", sprintf("fig_B_covid_control%s.png", sfx)),
             ncol = 2, width = 9, height = 13, caption = note)
  save_panel(pair("gdp_ag"), file.path("output", "figures", sprintf("fig_B_aggdp_covid%s.png", sfx)),
             ncol = 2, width = 9, height = 4.2, caption = note)
  save_panel(pair("gdp_foodbev"), file.path("output", "figures", sprintf("fig_B_foodbev_covid%s.png", sfx)),
             ncol = 2, width = 9, height = 4.2, caption = note)
  # paper version of the CPU-last robustness figure: adds food & beverage manufacturing GDP as a fifth row;
  # no embedded caption (the caption is in paper/main.tex).
  # The headline paper figures (surveys, GDP) are drawn by 16_paper_figs.R.
  dir.create(file.path("paper", "figures"), recursive = TRUE, showWarnings = FALSE)
  if (o == "last") save_panel(unlist(lapply(c(key, "gdp_foodbev"), pair), recursive = FALSE),
             file.path("paper", "figures", sprintf("fig_B_covid_control%s.png", sfx)),
             ncol = 2, width = 9, height = 13.5)

  tab <- do.call(rbind, lapply(c(key, "gdp_foodbev"), function(s) do.call(rbind, Map(function(v, nm)
    cbind(ordering = o, series = s, version = nm, res[[v]][[s]][, c("h", "beta", "se", "lo90", "hi90", "lo68", "hi68", "nobs")]),
    versions, names(versions)))))
  all_tab[[o]] <- tab
  cat(sprintf("\n=== %s: full sample vs baseline, horizons significant (h0-12) ===\n", orderings[[o]]$order_txt))
  for (s in c(key, "gdp_foodbev")) for (nm in names(versions)) { r <- tab[tab$series == s & tab$version == nm, ]
    cat(sprintf("%-12s %-38s trough %7.2f at h%-2d sig90: %-12s sig68: %s\n", s, nm, min(r$beta), r$h[which.min(r$beta)],
                paste(r$h[r$hi90 < 0 | r$lo90 > 0], collapse = ","), paste(r$h[r$hi68 < 0 | r$lo68 > 0], collapse = ","))) }
}
tab <- do.call(rbind, all_tab)
num <- sapply(tab, is.numeric); tab[num] <- lapply(tab[num], round, 2)
write.csv(tab, file.path("output", "tables", "B_covid_control_irfs.csv"), row.names = FALSE)
