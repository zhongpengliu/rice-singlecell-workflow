# ============================================================
# Step 14D：重新统计作者各器官、各重复的细胞数
# 保留原始sample名，另外显示Rep1、Rep2及器官合计。
# ============================================================

rm(list = ls())
library(Seurat)

ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"
obj <- readRDS(file.path(ROOT, "zuozhe/GSE232863_scRNA_omics.Rds"))

# 每个器官、每个原始sample统计一行。
author_counts <- as.data.frame(table(
  tissue = obj$tissue,
  sample = obj$sample
))
author_counts <- author_counts[author_counts$Freq > 0, ]
author_counts <- droplevels(author_counts)
names(author_counts)[3] <- "n_cells"
stopifnot(sum(author_counts$n_cells) == ncol(obj))

# 这个obj中的重复名末尾为1或2。
# 例如ST_1/ST_2、Bud_21/Bud_22、Seed_31/Seed_32。
# 保留sample原名，便于核对，不修改作者obj。
if (!all(grepl("[12]$", author_counts$sample))) {
  stop("存在末尾不是1/2的sample，请先核对原始样本名")
}
author_counts$replicate <- ifelse(
  grepl("1$", author_counts$sample), "Rep1", "Rep2"
)
author_counts <- author_counts[, c("tissue", "sample", "replicate", "n_cells")]
author_counts <- author_counts[order(author_counts$tissue, author_counts$replicate), ]
row.names(author_counts) <- NULL
print(author_counts)

# 每个器官一行，分别显示Rep1、Rep2和总数。
author_by_tissue <- as.data.frame.matrix(xtabs(
  n_cells ~ tissue + replicate,
  data = author_counts
))
author_by_tissue$Total <- rowSums(author_by_tissue)
author_by_tissue <- data.frame(
  tissue = rownames(author_by_tissue), author_by_tissue, row.names = NULL
)
print(author_by_tissue)

# 保存两张表，供后续CellBender版比较使用。
OUT_DIR <- file.path(ROOT, "results/analysis_2026/step14D_author_reference")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
write.csv(author_counts, file.path(OUT_DIR, "author_cells_by_sample.csv"), row.names = FALSE)
write.csv(author_by_tissue, file.path(OUT_DIR, "author_cells_by_tissue.csv"), row.names = FALSE)
