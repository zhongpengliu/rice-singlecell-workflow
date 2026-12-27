# 第 41 步。按指定模块数切树，另列旧版高度 6 的分配用于比较。恒定 regulon 不分组。
source("06_downstream/scripts/io.R")
source("06_downstream/scripts/figures.R")
args <- commandArgs(TRUE)
if (length(args) != 6L || !grepl("^[1-9][0-9]*$", args[5]))
  stop("用法：41_modules.R auc.csv metacells.tsv 第40步目录 输出目录 模块数 umap.tsv")
d <- args[3]
out <- args[4]
require_new(out)
k <- as.integer(args[5])
dat <- read_activity(args[1], args[2])
a <- dat$auc
tree <- readRDS(file.path(d, "tree.rds"))
valid <- apply(a, 2, sd) > 0
if (k < 2 || k > sum(valid) || !identical(tree$labels, colnames(a)[valid]) ||
    !identical(tree$labels[tree$order], readLines(file.path(d, "leaf_order.txt"))))
  stop("树、AUC 或模块数不匹配。")
csi <- read_matrix(file.path(d, "csi.tsv"))
umap <- read_matrix(args[6])
if (!identical(dimnames(csi), list(colnames(a), colnames(a))) ||
    !identical(dimnames(umap), list(rownames(a), c("UMAP1", "UMAP2"))) || !all(is.finite(umap)))
  stop("CSI 或 UMAP 与 AUC 的编号或顺序不符。")
csi <- csi[valid, valid, drop = FALSE]
m <- cutree(tree, k = k)
alt <- cutree(tree, h = 6)
module <- paste0("M", seq_len(k))
assignments <- data.frame(regulon = colnames(a), module = NA_character_, at_h6 = NA_character_)
assignments$module[valid] <- module[m]
assignments$at_h6[valid] <- paste0("M", alt)

# 先对模块内的 regulon 求均值，再对组内的 metacell 求均值。
activity <- sapply(seq_len(k), function(i) rowMeans(a[, names(m)[m == i], drop = FALSE]))
colnames(activity) <- module
save_result(out, function(dest) {
  write_tsv(assignments, file.path(dest, "modules.tsv"))
  write_matrix(activity, file.path(dest, "activity.tsv"))
  # 沿用第 37 步坐标，画每个模块的全部 metacell，不截断色阶。
  write_matrix(umap, file.path(dest, "umap.tsv"))
  for (label in module) {
    pts <- data.frame(umap, auc = activity[, label])
    p <- ggplot(pts[order(pts$auc), ], aes(UMAP1, UMAP2, colour = auc)) +
      geom_point(size = if (nrow(a) > 1000) 0.9 else 2.2, alpha = 0.85) +
      scale_colour_viridis_c(option = "C") + labs(title = paste("Module", label),
        subtitle = sprintf("Mean AUCell score across %d regulons", sum(assignments$module == label, na.rm = TRUE)),
        x = "UMAP 1", y = "UMAP 2", colour = "AUC") + paper()
    save_panel(p, dest, paste0("umap_", label), 7.4, 5.8)
  }
  annotation <- data.frame(Module = factor(module[m], levels = module), row.names = names(m))
  save_base(function() {
    pheatmap::pheatmap(csi, cluster_rows = tree, cluster_cols = tree, border_color = NA,
      annotation_row = annotation, annotation_col = annotation,
      annotation_colors = list(Module = palette_for(module)), main = "CSI by module",
      show_rownames = nrow(csi) <= 40, show_colnames = nrow(csi) <= 40,
      color = colorRampPalette(c("#F6F2DD", "#9DC5B2", "#247E7E", "#15364F"))(100),
      breaks = seq(0, 1, length.out = 101))
  }, dest, "module_csi", 10, 9)
  save_base(function() {
    plot(tree, labels = if (length(m) <= 45) tree$labels else FALSE, hang = -1, main = "CSI modules", xlab = "", sub = "", cex = 0.75)
    rect.hclust(tree, k = k, border = "#B04433")
  }, dest, "tree_cut", 10, 6)
  grouping <- list(organ = dat$meta$organ, cell_type = dat$meta$cell_group)
  for (name in names(grouping)) {
    g <- grouping[[name]]
    avg <- t(vapply(levels(g), function(level) colMeans(activity[g == level, , drop = FALSE]), numeric(k)))
    colnames(avg) <- module
    write_matrix(avg, file.path(dest, paste0(name, ".tsv")))
    p <- heat_panel(avg, paste("Module activity by", sub("_", " ", name)),
                    "Mean AUCell score across members, then across metacells", "AUC")
    save_panel(p, dest, name, max(9, k * 0.65 + 4), max(4, 2 + nrow(avg) * 0.27))
  }
  p <- ggplot(data.frame(i = seq_along(tree$height), height = tree$height), aes(i, height)) +
    geom_line(colour = "#24666F") + geom_point(size = 1.5, colour = "#24666F") +
    geom_vline(xintercept = length(m) - k + 0.5, colour = "#B04433", linetype = 2) +
    geom_hline(yintercept = 6, colour = "#6B5488", linetype = 3) +
    labs(title = "CSI clustering", x = "Merge number", y = "Complete-linkage height",
         subtitle = sprintf("Vertical line marks k = %d. Height 6 gives %d groups.", k, length(unique(alt)))) + paper()
  save_panel(p, dest, "cuts", 8, 5)
})
cat("k =", k, " counts", tabulate(m), " groups at h = 6:", length(unique(alt)), "\n")
