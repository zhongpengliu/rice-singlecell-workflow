# 输入：模块 10 的 metacell × regulon AUC。输出：Pearson 矩阵、有序热图和聚类树。
# 查看哪些 regulon 具有相似活性曲线。常量列无法计算相关系数，单独列出。
args <- commandArgs(trailingOnly = TRUE)
source(file.path(Sys.getenv("SCENIC_PROJECT_ROOT"), "modules/config_utils.R"))
cfg <- read_workflow_config(args[1])
out <- cfg$outputs$coactivity
if (file.exists(out)) stop("输出目录已存在：", out)
auc <- as.matrix(read.csv(cfg$inputs$auc, row.names = 1, check.names = FALSE))
stopifnot(is.numeric(auc), all(is.finite(auc)), all(auc >= 0), !anyDuplicated(colnames(auc)), nrow(auc) >= 2)
keep <- apply(auc, 2, sd) > 0
if (sum(keep) < 2) stop("至少需要两个有活性变化的 regulon")
pcc <- cor(auc[, keep, drop = FALSE], method = "pearson")
tree <- hclust(as.dist(1 - pcc), method = "average")
if (!dir.create(out, recursive = TRUE)) stop("无法创建目录：", out)
write.csv(pcc, file.path(out, "regulon_Pearson.csv"))
writeLines(colnames(auc)[!keep], file.path(out, "constant_regulons.txt"))
writeLines(tree$labels[tree$order], file.path(out, "heatmap_order.txt"))
saveRDS(tree, file.path(out, "regulon_tree.rds"))
pheatmap::pheatmap(pcc, cluster_rows = tree, cluster_cols = tree, border_color = NA,
  show_rownames = ncol(pcc) <= 40, show_colnames = ncol(pcc) <= 40,
  color = colorRampPalette(c("#235787", "white", "#a43a38"))(100),
  breaks = seq(-1, 1, length.out = 101), main = "Regulon coactivity across metacells",
  filename = file.path(out, "regulon_coactivity.pdf"))
