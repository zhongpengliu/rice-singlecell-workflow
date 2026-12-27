# 第 40 步。由非恒定 regulon 的 Pearson 相关计算 CSI 并聚类。这里只建树。
source("06_downstream/scripts/io.R")
source("06_downstream/scripts/figures.R")
args <- commandArgs(TRUE)
if (length(args) != 3L) stop("用法：40_csi.R auc.csv metacells.tsv 输出目录")
out <- args[3]
require_new(out)
a <- read_activity(args[1], args[2])$auc
keep <- apply(a, 2, sd) > 0
if (sum(keep) < 3) stop("CSI 至少需要 3 个非恒定 regulon。")
p <- cor(a[, keep, drop = FALSE])

# 与旧流程一致，排除本对成员后，分别数两行中严格小于当前相关系数的元素。
one <- function(i) {
  vapply(seq_len(ncol(p)), function(j) {
    other <- setdiff(seq_len(ncol(p)), c(i, j))
    (sum(p[i, other] < p[i, j]) + sum(p[j, other] < p[i, j])) / (2 * length(other))
  }, numeric(1))
}
csi <- do.call(rbind, parallel::mclapply(seq_len(nrow(p)), one, mc.cores = 4))
dimnames(csi) <- dimnames(p)
stopifnot(all(is.finite(csi)), all(csi >= 0 & csi <= 1), isSymmetric(csi))
tree <- hclust(dist(1 - csi), method = "complete")

# 恒定列在完整矩阵保留为 NA，不进树。保存树本身，避免从文本重建时数值舍入改变并列顺序。
full <- function(x) {
  m <- matrix(NA_real_, ncol(a), ncol(a), dimnames = list(colnames(a), colnames(a)))
  m[keep, keep] <- x
  m
}
save_result(out, function(d) {
  write_matrix(full(p), file.path(d, "pearson.tsv"))
  write_matrix(full(csi), file.path(d, "csi.tsv"))
  saveRDS(tree, file.path(d, "tree.rds"))
  write_tsv(data.frame(merge_step = seq_along(tree$height), height = tree$height), file.path(d, "heights.tsv"))
  writeLines(tree$labels[tree$order], file.path(d, "leaf_order.txt"))
  cols <- colorRampPalette(c("#F6F2DD", "#9DC5B2", "#247E7E", "#15364F"))(100)
  save_base(function() {
    pheatmap::pheatmap(csi, color = cols, breaks = seq(0, 1, length.out = 101), border_color = NA,
      cluster_rows = tree, cluster_cols = tree, show_rownames = nrow(p) <= 40, show_colnames = nrow(p) <= 40,
      main = sprintf("Connection specificity  |  %d regulons", nrow(p)))
  }, d, "csi", 9, 9)
})
