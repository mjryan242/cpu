# plot_functions.R -- impulse-response plots with nested 90% / 68% bands

suppressMessages({ library(ggplot2); library(patchwork) })

plot_irf <- function(res, title = "", ylab = "Response", show68 = TRUE) {
  g <- ggplot(res, aes(x = h)) +
    geom_ribbon(aes(ymin = lo90, ymax = hi90), fill = "grey70", alpha = 0.5)
  if (show68) g <- g + geom_ribbon(aes(ymin = lo68, ymax = hi68), fill = "grey45", alpha = 0.5)
  g + geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4) +
    geom_line(aes(y = beta), linewidth = 0.9) +
    geom_point(aes(y = beta), size = 1.1) +
    scale_x_continuous(breaks = seq(0, max(res$h), by = 2)) +
    labs(title = title, x = "Quarters after a 1-SD CPU shock", y = ylab) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 10, face = "bold"))
}

# overlay several specifications (list of named results) on one axis, 90% bands only
plot_irf_compare <- function(res_list, title = "", ylab = "Response") {
  d <- do.call(rbind, Map(function(r, nm) cbind(r, spec = nm), res_list, names(res_list)))
  d$spec <- factor(d$spec, levels = names(res_list))
  ggplot(d, aes(x = h, colour = spec, fill = spec)) +
    geom_ribbon(aes(ymin = lo90, ymax = hi90), alpha = 0.12, colour = NA) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4) +
    geom_line(aes(y = beta), linewidth = 0.8) +
    scale_x_continuous(breaks = seq(0, max(d$h), by = 2)) +
    labs(title = title, x = "Quarters after a 1-SD CPU shock", y = ylab, colour = NULL, fill = NULL) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank(), legend.position = "bottom",
          plot.title = element_text(size = 10, face = "bold"))
}

save_panel <- function(plots, file, ncol = 2, width = 9, height = 6.5, caption = NULL) {
  p <- wrap_plots(plots, ncol = ncol) + plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
  if (!is.null(caption)) p <- p + plot_annotation(caption = paste(strwrap(caption, 150), collapse = "\n"))
  ggsave(file, p, width = width, height = height, dpi = 300)
  invisible(p)
}
