# 19_fig_cpu_epu.R
# NZ Climate Policy Uncertainty (CPU) index vs NZ Economic Policy Uncertainty (EPU, news-based, quarterly average
# of the monthly index), 2000Q1-2025Q4. Both are standardised over the sample (mean 0, SD 1) on the same basis:
# levels. (The LPs use log EPU; the log and level versions correlate highly, and the level is easier to read.)
# Reports correlations in levels and in quarterly changes, and the quarters where the two diverge most.

suppressMessages(library(ggplot2))
pb <- read.csv(file.path("data", "panel_b.csv"))
d  <- pb[!is.na(pb$cpu) & !is.na(pb$epu_raw) & pb$year <= 2025, c("quarter", "year", "qtr", "cpu", "epu_raw", "epu")]
z  <- function(x) (x - mean(x)) / sd(x)
d$cpu_z <- z(d$cpu)
d$epu_z <- z(d$epu_raw)
d$date  <- d$year + (d$qtr - 0.5) / 4

r_lvl  <- cor(d$cpu_z, d$epu_z)
r_log  <- cor(d$cpu_z, d$epu)                   # vs the log-EPU control used in the LPs
r_diff <- cor(diff(d$cpu_z), diff(d$epu_z))
cat(sprintf("CPU vs EPU, %s to %s (n = %d): corr levels %.2f; vs log EPU %.2f; quarterly changes %.2f\n",
            d$quarter[1], tail(d$quarter, 1), nrow(d), r_lvl, r_log, r_diff))
d$gap <- d$cpu_z - d$epu_z
cat("\nLargest CPU-above-EPU gaps:\n"); print(head(d[order(-d$gap), c("quarter", "cpu_z", "epu_z", "gap")], 6), row.names = FALSE, digits = 2)
cat("\nLargest EPU-above-CPU gaps:\n"); print(head(d[order(d$gap), c("quarter", "cpu_z", "epu_z", "gap")], 6), row.names = FALSE, digits = 2)
for (p0 in list(c(2000, 2009), c(2010, 2019), c(2020, 2025))) {
  k <- d$year >= p0[1] & d$year <= p0[2]
  cat(sprintf("corr %d-%d: %.2f\n", p0[1], p0[2], cor(d$cpu_z[k], d$epu_z[k])))
}

long <- rbind(data.frame(date = d$date, value = d$cpu_z, series = "Climate policy uncertainty (CPU)"),
              data.frame(date = d$date, value = d$epu_z, series = "Economic policy uncertainty (EPU)"))
long$series <- factor(long$series, levels = c("Climate policy uncertainty (CPU)", "Economic policy uncertainty (EPU)"))
cols <- c(`Climate policy uncertainty (CPU)` = "#257de0", `Economic policy uncertainty (EPU)` = "#f47230")
ltys <- c(`Climate policy uncertainty (CPU)` = "solid",   `Economic policy uncertainty (EPU)` = "22")

ev <- data.frame(date  = c(2008.70, 2019.85, 2020.25, 2022.38),
                 label = c("ETS Act 2008", "Zero Carbon Act", "COVID-19", "First ERP; HWEN pricing"))
ytop <- max(long$value) + 0.6
ev$y <- ytop - c(0, 0, 0.45, 0.9)

p <- ggplot(long, aes(date, value, colour = series, linetype = series)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") +
  geom_vline(data = ev, aes(xintercept = date), linetype = "dotted", linewidth = 0.3, colour = "grey45", inherit.aes = FALSE) +
  geom_label(data = ev, aes(date, y, label = label), size = 2.5, colour = "grey20", linewidth = 0, fill = "white",
             alpha = 0.85, label.padding = unit(0.12, "lines"), inherit.aes = FALSE) +
  geom_line(linewidth = 0.6) +
  scale_colour_manual(values = cols, name = NULL) +
  scale_linetype_manual(values = ltys, name = NULL) +
  scale_x_continuous(breaks = seq(2000, 2026, 2), expand = c(0.01, 0)) +
  coord_cartesian(ylim = c(min(long$value) - 0.2, ytop + 0.2)) +
  labs(x = NULL, y = "Standard deviations from 2000-2025 mean") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "grey92"),
        legend.position = "bottom", legend.key.width = unit(1.6, "lines"))

ggsave(file.path("output", "figures", "fig_cpu_vs_epu.png"),
       p + labs(caption = sprintf(paste("Quarterly, %s to %s; both indices standardised in levels. Correlation: %.2f in levels,",
                                        "%.2f in quarterly changes. EPU: news-based NZ economic policy uncertainty index."),
                                  d$quarter[1], tail(d$quarter, 1), r_lvl, r_diff)) +
         theme(plot.caption = element_text(size = 7.5, colour = "grey30")),
       width = 9, height = 4.2, dpi = 300)
dir.create(file.path("paper", "figures"), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path("paper", "figures", "fig_cpu_vs_epu.png"), p, width = 9, height = 4.2, dpi = 300)
