# 第 39 步。器官和细胞类型分别计算 RSS，沿用 1 - JSD（以 2 为底）。
source("06_downstream/scripts/io.R")
source("06_downstream/scripts/figures.R")
args <- commandArgs(TRUE)
if (length(args) != 3L) stop("用法：39_rss.R auc.csv metacells.tsv 输出目录")
out <- args[3]
require_new(out)
dat <- read_activity(args[1], args[2])
a <- dat$auc
groups <- list(organ = dat$meta$organ, cell_type = dat$meta$cell_group)

score <- function(g) {
  one <- function(j) {
    x <- a[, j]
    vapply(levels(g), function(k) {
      if (!sum(x)) return(NA_real_)
      y <- as.numeric(g == k)
      unname(suppressMessages(1 - philentropy::JSD(rbind(x, y), unit = "log2", est.prob = "empirical")))
    }, numeric(1))
  }
  mat <- do.call(rbind, parallel::mclapply(seq_len(ncol(a)), one, mc.cores = 4))
  dimnames(mat) <- list(colnames(a), levels(g))
  if (!is.numeric(mat) || any(!is.finite(mat[colSums(a) > 0, ]))) stop("RSS 出现意外缺失值。")
  mat
}

# 每组一页，保留全部有定义的分数。右侧表列出前五名，避免在曲线上堆叠标签。
draw_ranks <- function(ranks, groups, name, folder) {
  stem <- file.path(folder, paste0("rank_", name))
  dir.create(stem)
  cairo_pdf(paste0(stem, ".pdf"), width = 8.5, height = 5.5, onefile = TRUE)
  on.exit(dev.off())
  for (i in seq_along(groups)) {
    tab <- ranks[ranks$group == groups[i] & is.finite(ranks$RSS), ]
    top <- head(tab, 5)
    top$label <- sprintf("%d   %s    %.4f", top$rank, top$regulon, top$RSS)
    # 只缩放本组图的纵轴，保留零点与全部观测值。
    upper <- max(0.001, tab$RSS)
    top$y <- upper * seq(0.88, 0.32, length.out = nrow(top))
    span <- max(tab$rank)
    p <- ggplot(tab, aes(rank, RSS)) +
      geom_point(colour = "#286B76", size = 1.5) +
      geom_point(data = top, colour = "#BD4A2F", size = 2.3) +
      geom_text(data = top, aes(x = span * 1.12, y = y, label = label),
                hjust = 0, colour = "#19384E", size = 3.3) +
      scale_x_continuous(limits = c(0, span * 1.95), breaks = unique(round(seq(1, span, length.out = 5)))) +
      expand_limits(y = c(0, upper)) +
      labs(title = groups[i], subtitle = sprintf("%d metacells  |  Top five in orange  |  Group-specific y-axis", tab$n_metacells[1]),
           x = "Rank", y = "Regulon specificity score") + paper() +
      theme(panel.grid.major.x = element_blank())
    print(p)
    ggsave(file.path(stem, sprintf("%02d.png", i)), p, width = 8.5, height = 5.5,
           dpi = 240, bg = "white", type = "cairo")
  }
}

save_result(out, function(d) {
  full <- list()
  for (name in names(groups)) {
    g <- groups[[name]]
    rss <- score(g)
    write_matrix(rss, file.path(d, paste0("rss_", name, ".tsv")))
    ranks <- do.call(rbind, lapply(levels(g), function(k) {
      v <- setNames(as.numeric(rss[, k]), rownames(rss))
      o <- order(-v, names(v), na.last = TRUE)
      data.frame(grouping = name, group = k, n_metacells = sum(g == k), regulon = names(v)[o],
                 RSS = unname(v[o]), rank = ifelse(is.finite(v[o]), seq_along(v), NA_integer_))
    }))
    full[[name]] <- ranks
    finite <- rss[rowSums(is.finite(rss)) == ncol(rss), , drop = FALSE]
    if (!nrow(finite)) stop("没有可展示的 RSS。")
    draw_ranks(ranks, levels(g), name, d)
    # 沿用 pheatmap 的默认行聚类。图和行号表使用同一棵树。
    tree <- if (nrow(finite) > 1) hclust(dist(finite), method = "complete") else FALSE
    ids <- if (isFALSE(tree)) rownames(finite) else tree$labels[tree$order]
    writeLines(ids, file.path(d, paste0("heatmap_", name, "_order.txt")))
    save_base(function() {
      pheatmap::pheatmap(finite, cluster_rows = tree, cluster_cols = FALSE, border_color = NA,
        color = colorRampPalette(c("#F7F5E9", "#80BEB4", "#245C77", "#142F42"))(100),
        main = paste("RSS by", sub("_", " ", name)), fontsize_row = 7, fontsize_col = 9,
        show_rownames = nrow(finite) <= 200)
    }, d, paste0("heatmap_", name), max(8, ncol(rss) * 0.43 + 4), max(7, min(28, nrow(finite) * 0.12 + 3)))
    top <- subset(ranks, !is.na(rank) & rank <= 5)
    top$group <- factor(top$group, levels = rev(levels(g)))
    p <- ggplot(top, aes(factor(rank), group, fill = RSS)) +
      geom_tile(colour = "white", linewidth = 0.8) +
      geom_text(aes(label = sub("(+)", "", regulon, fixed = TRUE)), size = 3, colour = "#16384B") +
      scale_fill_gradient(low = "#F6F4E9", high = "#6EB6AE") +
      scale_x_discrete(position = "top", expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
      labs(title = paste("Top regulons by", sub("_", " ", name)), x = NULL, y = NULL,
           subtitle = "Within-group rank by regulon specificity score") +
      paper() + theme(panel.grid.major = element_blank(), legend.position = "bottom")
    save_panel(p, d, paste0("top_", name), 12, 2.4 + 0.4 * nlevels(g))
  }
  write_tsv(do.call(rbind, full), file.path(d, "rss_ranks.tsv"))
})
