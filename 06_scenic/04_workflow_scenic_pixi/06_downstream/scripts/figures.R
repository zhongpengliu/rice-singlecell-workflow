# 统一图形外观。单图同时输出 PDF 和 240 dpi PNG。
suppressPackageStartupMessages(library(ggplot2))

paper <- function() {
  theme_minimal(base_size = 11) +
    theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#E3E9EB", linewidth = 0.28),
          plot.title = element_text(face = "bold", colour = "#142F42", size = 16),
          plot.subtitle = element_text(colour = "#425C6A", margin = margin(b = 13)),
          plot.caption = element_text(colour = "#536973", hjust = 0, margin = margin(t = 10)),
          plot.title.position = "plot", plot.caption.position = "plot",
          axis.text = element_text(colour = "#243F4B"), strip.text = element_text(face = "bold"),
          plot.margin = margin(14, 18, 14, 14))
}

palette_for <- function(groups) {
  colors <- c("#21777F", "#C86643", "#3E5F9A", "#917432", "#945A81", "#4A855B", "#685CA4", "#B54562")
  if (length(groups) > length(colors)) colors <- hcl.colors(length(groups), "Dark 3")
  setNames(colors[seq_along(groups)], groups)
}

save_panel <- function(p, folder, name, width, height) {
  stem <- file.path(folder, name)
  ggsave(paste0(stem, ".pdf"), p, width = width, height = height, bg = "white", device = cairo_pdf)
  ggsave(paste0(stem, ".png"), p, width = width, height = height, dpi = 240, bg = "white", type = "cairo")
}

# pheatmap 和基础 R 图需要分别在两个设备上绘制。
save_base <- function(draw, folder, name, width, height) {
  stem <- file.path(folder, name)
  cairo_pdf(paste0(stem, ".pdf"), width = width, height = height)
  draw()
  dev.off()
  png(paste0(stem, ".png"), width = width, height = height, units = "in", res = 240, type = "cairo")
  draw()
  dev.off()
}

heat_panel <- function(x, title, subtitle, key, centered = FALSE, limits = NULL) {
  tab <- data.frame(row = factor(rownames(x)[row(x)], levels = rev(rownames(x))),
                    col = factor(colnames(x)[col(x)], levels = colnames(x)), value = c(x))
  p <- ggplot(tab, aes(col, row, fill = value)) + geom_tile(colour = "white", linewidth = 0.3) +
    labs(title = title, subtitle = subtitle, fill = key, x = NULL, y = NULL) +
    scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
    paper() + theme(panel.grid.major = element_blank(), axis.text.x = element_text(angle = 35, hjust = 1))
  if (centered)
    p + scale_fill_gradient2(low = "#33637E", mid = "#FAF9F3", high = "#B94732", midpoint = 0)
  else
    p + scale_fill_gradientn(colours = c("#F3F1DC", "#94C6AE", "#268283", "#173957"), limits = limits)
}
