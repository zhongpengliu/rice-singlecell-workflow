# 第 37 步。UMAP 直接用全量 AUC。PCA 使用缩放后的非恒定列。
source("06_downstream/scripts/io.R")
source("06_downstream/scripts/figures.R")
args <- commandArgs(TRUE)
if (length(args) != 3L) stop("用法：37_embedding.R auc.csv metacells.tsv 输出目录")
out <- args[3]
require_new(out)
dat <- read_activity(args[1], args[2])
a <- dat$auc
keep <- apply(a, 2, sd) > 0
if (nrow(a) <= 30 || sum(keep) < 3) stop("至少需要 31 个 metacell 和 3 个非恒定 regulon。")

set.seed(42)
umap <- uwot::umap(a, n_neighbors = 30, metric = "correlation", min_dist = 0.3, spread = 1,
                   n_threads = 1, n_sgd_threads = 1, scale = FALSE, verbose = FALSE)
dimnames(umap) <- list(rownames(a), c("UMAP1", "UMAP2"))
x <- scale(a[, keep, drop = FALSE])
x[x > 10] <- 10
x[x < -10] <- -10
k <- min(50L, nrow(x) - 1L, ncol(x) - 1L)
pca <- prcomp(x, center = FALSE, scale. = FALSE, rank. = k)
frac <- pca$sdev^2 / sum(pca$sdev^2)
loading <- matrix(NA_real_, ncol(a), k, dimnames = list(colnames(a), colnames(pca$x)))
loading[keep, ] <- pca$rotation
stopifnot(all(is.finite(umap)), all(is.finite(pca$x)))

draw <- function(coords, group, title, xlab, ylab) {
  data <- data.frame(x = coords[, 1], y = coords[, 2], group = group)
  colors <- palette_for(levels(group))
  if ("Unknown" %in% names(colors)) colors["Unknown"] <- "#878D92"
  ggplot(data, aes(x, y, colour = group)) +
    geom_point(size = if (nrow(data) > 1000) 0.85 else 1.8, alpha = 0.78) +
    scale_colour_manual(values = colors) +
    guides(colour = guide_legend(ncol = if (nlevels(group) > 18) 2 else 1,
                                 override.aes = list(size = 2.7, alpha = 1))) +
    labs(title = title, subtitle = sprintf("%s metacells  |  AUCell activity", format(nrow(data), big.mark = ",")),
         x = xlab, y = ylab, colour = NULL) + paper() + theme(legend.text = element_text(size = 8))
}

save_result(out, function(d) {
  write_matrix(umap, file.path(d, "umap.tsv"))
  write_matrix(pca$x, file.path(d, "pca.tsv"))
  write_matrix(loading, file.path(d, "loadings.tsv"))
  variance <- data.frame(PC = colnames(pca$x), sd = pca$sdev[seq_len(k)],
                         fraction = frac[seq_len(k)], cumulative = cumsum(frac[seq_len(k)]))
  write_tsv(variance, file.path(d, "variance.tsv"))
  elbow <- ggplot(variance, aes(seq_len(k), 100 * fraction)) +
    geom_col(fill = "#246F79", width = 0.75) +
    labs(title = "Variance explained by principal component", x = "Principal component",
         y = "Explained variance (%)", subtitle = sprintf("First %d components explain %.1f%% of variance",
                                                k, 100 * variance$cumulative[k])) + paper()
  save_panel(elbow, d, "elbow", 8, 5)
  # 只标注前两个主成分平面中载荷向量最长的 10 个 regulon。
  load <- data.frame(regulon = rownames(pca$rotation), pca$rotation[, 1:2])
  selected <- head(order(-(load$PC1^2 + load$PC2^2), load$regulon), 10)
  scatter <- ggplot(load, aes(PC1, PC2)) +
    geom_hline(yintercept = 0, colour = "#9CA7A9", linewidth = 0.35) +
    geom_vline(xintercept = 0, colour = "#9CA7A9", linewidth = 0.35) +
    geom_point(colour = "#197479", size = 2) +
    ggrepel::geom_text_repel(data = load[selected, ], aes(label = regulon), seed = 42,
                             size = 3.2, max.overlaps = Inf, colour = "#19384E") +
    labs(title = "Regulon loadings", subtitle = "Labels identify up to ten regulons farthest from the origin",
         x = "PC 1 loading", y = "PC 2 loading") + paper()
  save_panel(scatter, d, "loadings", 9, 6)
  groups <- list(organ = dat$meta$organ, cell_type = dat$meta$cell_group)
  for (name in names(groups)) {
    g <- groups[[name]]
    w <- if (nlevels(g) > 18) 13.5 else 9.5
    label <- if (name == "organ") "organ" else "cell type"
    u <- draw(umap, g, paste("UMAP by", label), "UMAP 1", "UMAP 2")
    p <- draw(pca$x, g, paste("PCA by", label),
              sprintf("PC 1 (%.1f%%)", 100 * frac[1]), sprintf("PC 2 (%.1f%%)", 100 * frac[2]))
    save_panel(u, d, paste0("umap_", name), w, 6.5)
    save_panel(p, d, paste0("pca_", name), w, 6.5)
  }
})
