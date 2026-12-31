# 19_fig_cpu_epu.R
# NZ Climate Policy Uncertainty (CPU) index vs NZ Economic Policy Uncertainty (EPU, news-based, quarterly average
# of the monthly index), 2000Q1-2025Q4. Both are standardised over the sample (mean 0, SD 1) on the same basis:
# levels. (The LPs use log EPU; the log and level versions correlate highly, and the level is easier to read.)
# Also plots the NZ climate policy uncertainty series of Basaglia et al. (2025): monthly, from policyuncertainty.com
# (data/raw_new/basaglia_cpu_nz_monthly.csv), averaged to quarters and standardised in the same way.
# Reports correlations in levels and in quarterly changes, and the quarters where the two diverge most.

suppressMessages(library(ggplot2))
pb <- read.csv(file.path("data", "panel_b.csv"))
d  <- pb[!is.na(pb$cpu) & !is.na(pb$epu_raw) & pb$year <= 2025, c("quarter", "year", "qtr", "cpu", "epu_raw", "epu")]
z  <- function(x) (x - mean(x)) / sd(x)
d$cpu_z <- z(d$cpu)
d$epu_z <- z(d$epu_raw)
d$date  <- d$year + (d$qtr - 0.5) / 4

b <- read.csv(file.path("data", "raw_new", "basaglia_cpu_nz_monthly.csv"))
b <- b[grepl("^[0-9]{4}m[0-9]+$", b$monthly), ]
b$year <- as.integer(sub("m.*", "", b$monthly)); b$qtr <- (as.integer(sub(".*m", "", b$monthly)) - 1) %/% 3 + 1
b <- b[b$year >= 2000 & b$year <= 2025, ]; stopifnot(nrow(b) == 312, !anyNA(b$CPU_NZ), nrow(d) == 104)
bq <- aggregate(CPU_NZ ~ year + qtr, b, mean)
d <- d[order(d$year, d$qtr), ]
d$bas_z <- z(bq$CPU_NZ[match(paste(d$year, d$qtr), paste(bq$year, bq$qtr))])
cat(sprintf("Basaglia et al. vs our CPU: levels %.2f, changes %.2f; vs EPU: levels %.2f, changes %.2f\n",
            cor(d$cpu_z, d$bas_z), cor(diff(d$cpu_z), diff(d$bas_z)), cor(d$epu_z, d$bas_z), cor(diff(d$epu_z), diff(d$bas_z))))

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

nm <- c("Climate policy uncertainty (this paper)", "Climate policy uncertainty (Basaglia et al., 2025)",
        "Economic policy uncertainty")
long <- data.frame(date = rep(d$date, 3), value = c(d$cpu_z, d$bas_z, d$epu_z), series = factor(rep(nm, each = nrow(d)), levels = nm))
cols <- setNames(c("#257de0", "#222222", "#f47230"), nm)
ltys <- setNames(c("solid", "solid", "42"), nm)
lwds <- setNames(c(0.85, 0.5, 0.5), nm)

ev <- data.frame(date  = c(2008.70, 2019.85, 2020.25, 2022.38),
                 label = c("ETS Act 2008", "Zero Carbon Act", "COVID-19", "First ERP; HWEN pricing"))
ytop <- max(long$value) + 0.6
ev$y <- ytop - c(0, 0, 0.45, 0.9)

p <- ggplot(long, aes(date, value, colour = series, linetype = series, linewidth = series)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") +
  geom_vline(data = ev, aes(xintercept = date), linetype = "dotted", linewidth = 0.3, colour = "grey45", inherit.aes = FALSE) +
  geom_label(data = ev, aes(date, y, label = label), size = 2.5, colour = "grey20", linewidth = 0, fill = "white",
             alpha = 0.85, label.padding = unit(0.12, "lines"), inherit.aes = FALSE) +
  geom_line(data = long[long$series != nm[1], ]) + geom_line(data = long[long$series == nm[1], ]) +
  scale_colour_manual(values = cols, breaks = nm, name = NULL) +
  scale_linetype_manual(values = ltys, breaks = nm, name = NULL) +
  scale_linewidth_manual(values = lwds, breaks = nm, name = NULL) +
  scale_x_continuous(breaks = seq(2000, 2026, 2), expand = c(0.01, 0)) +
  coord_cartesian(ylim = c(min(long$value) - 0.2, ytop + 0.2)) +
  labs(x = NULL, y = "Standard deviations from 2000-2025 mean") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "grey92"),
        legend.position = "bottom", legend.key.width = unit(1.6, "lines"))

ggsave(file.path("output", "figures", "fig_cpu_vs_epu.png"),
       p + labs(caption = sprintf(paste("Quarterly, %s to %s; indices standardised in levels. CPU (this paper) and EPU: correlation %.2f in levels,",
                                        "%.2f in quarterly changes. EPU: news-based NZ economic policy uncertainty index."),
                                  d$quarter[1], tail(d$quarter, 1), r_lvl, r_diff)) +
         theme(plot.caption = element_text(size = 7.5, colour = "grey30")),
       width = 9, height = 4.2, dpi = 300)
dir.create(file.path("paper", "figures"), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path("paper", "figures", "fig_cpu_vs_epu.png"), p, width = 9, height = 4.2, dpi = 300)
