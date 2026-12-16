# 06_fig_cpu_index.R
# The New Zealand Climate Policy Uncertainty (CPU) index, 2000Q1-2025Q4 (standardised, as used in
# the local projections), with selected climate-policy developments from Sophie's Section 3.3 and
# shading for Labour-led / National-led governments.
# Also copies the figures used in the paper into paper/figures/ (paper versions carry no embedded
# caption; the caption lives in the .tex file).

suppressMessages(library(ggplot2))
pb <- read.csv(file.path("data", "panel_b.csv"))
d  <- pb[!is.na(pb$cpu), c("year", "qtr", "cpu")]
d$date <- d$year + (d$qtr - 0.5) / 4                     # mid-quarter, in decimal years

# Governments (election dates; decimal years)
gov <- data.frame(start = c(2000, 2008 + 312 / 366, 2017 + 292 / 365, 2023 + 287 / 365),
                  end   = c(2008 + 312 / 366, 2017 + 292 / 365, 2023 + 287 / 365, 2026),
                  govt  = c("Labour-led", "National-led", "Labour-led", "National-led"))
# Events discussed in the dissertation's historical validation (Section 3.3)
ev <- data.frame(
  date  = c(2002.95, 2008.70, 2015.95, 2019.85, 2020.25, 2022.38, 2023.79),
  label = c("Kyoto ratified;\nCCRA 2002", "ETS Act\n2008", "Paris\nAgreement", "Zero Carbon\nAct passed",
            "COVID-19", "First ERP;\nHWEN pricing", "2023\nelection"))
ytop <- max(d$cpu) + 0.9
ev$y <- ytop - c(0, 0.55, 0, 0.55, 1.1, 0, 0.55)

p <- ggplot() +
  geom_rect(data = gov, aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf, fill = govt), alpha = 0.18) +
  scale_fill_manual(values = c(`Labour-led` = "#d7301f", `National-led` = "#2b6cb0"), name = NULL) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3, colour = "grey40") +
  geom_vline(data = ev, aes(xintercept = date), linetype = "dotted", linewidth = 0.35, colour = "grey30") +
  geom_line(data = d, aes(date, cpu), linewidth = 0.7) +
  geom_label(data = ev, aes(date, y, label = label), size = 2.5, lineheight = 0.85,
             linewidth = 0, fill = "white", alpha = 0.85, label.padding = unit(0.12, "lines")) +
  scale_x_continuous(breaks = seq(2000, 2026, 2), expand = c(0.01, 0)) +
  coord_cartesian(ylim = c(min(d$cpu) - 0.2, ytop + 0.25)) +
  labs(x = NULL, y = "CPU index (standard deviations)") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")

ggsave(file.path("output", "figures", "fig_cpu_index.png"), p, width = 9, height = 4.2, dpi = 300)

# ---- figures for the paper (no embedded captions) ----------------------------------------
pdir <- file.path("paper", "figures"); dir.create(pdir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(pdir, "fig_cpu_index.png"), p, width = 9, height = 4.2, dpi = 300)
cat("CPU index figure written.\n")
