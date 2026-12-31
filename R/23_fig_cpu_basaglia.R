# 23_fig_cpu_basaglia.R
# Figure A1: our NZ CPU index against the NZ series of Basaglia et al. (2025), with the same
# climate-policy events and government shading as 06_fig_cpu_index.R.
# Source: data/raw_new/basaglia_cpu_nz_monthly.csv (CPU_NZ, monthly, from policyuncertainty.com), averaged to
# quarters. Both indices are standardised over 2000Q1-2025Q4 (mean 0, SD 1).

suppressMessages(library(ggplot2))
z  <- function(x) (x - mean(x)) / sd(x)
pb <- read.csv(file.path("data", "panel_b.csv"))
d  <- pb[!is.na(pb$cpu), c("year", "qtr", "cpu")]
b  <- read.csv(file.path("data", "raw_new", "basaglia_cpu_nz_monthly.csv"))
b  <- b[grepl("^[0-9]{4}m[0-9]+$", b$monthly), ]
b$year <- as.integer(sub("m.*", "", b$monthly))
b$qtr  <- (as.integer(sub(".*m", "", b$monthly)) - 1) %/% 3 + 1
b  <- b[b$year >= 2000 & b$year <= 2025, ]
stopifnot(nrow(b) == 312, !anyNA(b$CPU_NZ))
d  <- merge(d, aggregate(CPU_NZ ~ year + qtr, b, mean), by = c("year", "qtr"))
d  <- d[order(d$year, d$qtr), ]
stopifnot(nrow(d) == 104)
d$date <- d$year + (d$qtr - 0.5) / 4                     # mid-quarter, in decimal years
d$ours <- z(d$cpu); d$theirs <- z(d$CPU_NZ)
cat(sprintf("Correlation, ours vs Basaglia et al.: levels %.2f, quarterly changes %.2f (n = %d)\n",
            cor(d$ours, d$theirs), cor(diff(d$ours), diff(d$theirs)), nrow(d)))

# Governments and events: as in 06_fig_cpu_index.R
gov <- data.frame(start = c(2000, 2008 + 312 / 366, 2017 + 292 / 365, 2023 + 287 / 365),
                  end   = c(2008 + 312 / 366, 2017 + 292 / 365, 2023 + 287 / 365, 2026),
                  govt  = c("Labour-led", "National-led", "Labour-led", "National-led"))
ev <- data.frame(
  date  = c(2002.95, 2008.70, 2015.95, 2019.85, 2020.25, 2022.38, 2023.79),
  label = c("Kyoto ratified;\nCCRA 2002", "ETS Act\n2008", "Paris\nAgreement", "Zero Carbon\nAct passed",
            "COVID-19", "First ERP;\nHWEN pricing", "2023\nelection"))
ytop <- max(d$ours, d$theirs) + 1.5
ev$y <- ytop - c(0, 0.6, 0, 0.6, 1.15, 0, 0.6)

labs2 <- c("This paper", "Basaglia et al. (2025)")
long <- data.frame(date = rep(d$date, 2), value = c(d$ours, d$theirs),
                   series = factor(rep(labs2, each = nrow(d)), levels = labs2))
p <- ggplot() +
  geom_rect(data = gov, aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf, fill = govt), alpha = 0.14) +
  scale_fill_manual(values = c(`Labour-led` = "#d7301f", `National-led` = "#2b6cb0"), name = NULL) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3, colour = "grey40") +
  geom_vline(data = ev, aes(xintercept = date), linetype = "dotted", linewidth = 0.35, colour = "grey30") +
  geom_line(data = long[long$series == labs2[2], ], aes(date, value, colour = series, linetype = series), linewidth = 0.6) +
  geom_line(data = long[long$series == labs2[1], ], aes(date, value, colour = series, linetype = series), linewidth = 0.8) +
  scale_colour_manual(values = setNames(c("black", "#00857a"), labs2), breaks = labs2, name = NULL) +
  scale_linetype_manual(values = setNames(c("solid", "32"), labs2), breaks = labs2, name = NULL) +
  geom_label(data = ev, aes(date, y, label = label), size = 2.5, lineheight = 0.85,
             linewidth = 0, fill = "white", alpha = 0.85, label.padding = unit(0.12, "lines")) +
  scale_x_continuous(breaks = seq(2000, 2026, 2), expand = c(0.01, 0)) +
  coord_cartesian(ylim = c(min(long$value) - 0.2, ytop + 0.25)) +
  labs(x = NULL, y = "CPU index (standard deviations)") +
  guides(colour = guide_legend(order = 1), linetype = guide_legend(order = 1), fill = guide_legend(order = 2)) +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), legend.position = "bottom",
        legend.key.width = unit(1.7, "lines"))

for (f in c(file.path("output", "figures"), file.path("paper", "figures")))
  ggsave(file.path(f, "fig_cpu_index_basaglia.png"), p, width = 9, height = 4.4, dpi = 300)
