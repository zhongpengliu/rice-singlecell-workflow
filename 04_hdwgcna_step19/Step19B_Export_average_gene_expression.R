# ============================================================
# Step 19B：导出不同分组的平均基因表达
#
# 输入：Step19最终hdWGCNA对象
# 输出：按组织、细胞类型和样本等分组的平均表达表
#
# 本脚本只汇总表达，不修改Step19对象，也不重新运行hdWGCNA。
# 所有输出均为“基因在行、分组在列”。
# ============================================================

rm(list = ls())
library(Seurat)

# ============================================================
# Step 19B.1：输入和输出路径
# ============================================================

ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"

INPUT_RDS <- file.path(
  ROOT,
  "results/analysis_2026/step19_hdwgcna_author_arc_raw",
  "eight_organs_hdwgcna.rds"
)

OUT_DIR <- file.path(
  ROOT,
  "results/analysis_2026/step19_hdwgcna_author_arc_raw",
  "average_expression"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# Step 19B.2：读取并检查对象
# ============================================================

alldata <- readRDS(INPUT_RDS)
DefaultAssay(alldata) <- "RNA"

required_metadata <- c("tissue", "sample", "cell_type")
missing_metadata <- setdiff(required_metadata, colnames(alldata[[]]))

if (length(missing_metadata) > 0L) {
  stop("对象缺少metadata列：", paste(missing_metadata, collapse = ", "))
}

if (anyNA(alldata[[]][, required_metadata, drop = FALSE])) {
  stop("tissue、sample或cell_type中存在NA")
}

if (!"data" %in% Layers(alldata[["RNA"]])) {
  stop("RNA assay缺少data层，请检查Step19的NormalizeData结果")
}

cat("细胞数：", ncol(alldata), "\n")
cat("RNA基因数：", nrow(alldata[["RNA"]]), "\n")

# AverageExpression读取RNA data时，会先将log1p表达还原到非对数尺度，
# 再计算每组细胞的平均标准化表达。

# ============================================================
# Step 19B.3：按组织计算平均表达
# ============================================================

average_by_tissue <- AverageExpression(
  alldata,
  assays = "RNA",
  layer = "data",
  group.by = "tissue",
  return.seurat = FALSE,
  verbose = FALSE
)$RNA

write.csv(
  data.frame(
    gene = rownames(average_by_tissue),
    as.matrix(average_by_tissue),
    check.names = FALSE
  ),
  file.path(OUT_DIR, "genes_by_tissue.csv"),
  row.names = FALSE
)

# ============================================================
# Step 19B.4：按细胞类型计算平均表达
#
# 同名细胞类型会跨组织合并，适合观察该细胞类型的总体表达。
# ============================================================

average_by_cell_type <- AverageExpression(
  alldata,
  assays = "RNA",
  layer = "data",
  group.by = "cell_type",
  return.seurat = FALSE,
  verbose = FALSE
)$RNA

write.csv(
  data.frame(
    gene = rownames(average_by_cell_type),
    as.matrix(average_by_cell_type),
    check.names = FALSE
  ),
  file.path(OUT_DIR, "genes_by_cell_type.csv"),
  row.names = FALSE
)

# ============================================================
# Step 19B.5：按“组织 + 细胞类型”计算平均表达
#
# 这是解释细胞类型表达时最推荐的表，因为不会把不同组织中的
# 同名细胞类型直接合并。
# ============================================================

average_by_tissue_celltype <- AverageExpression(
  alldata,
  assays = "RNA",
  layer = "data",
  group.by = c("tissue", "cell_type"),
  return.seurat = FALSE,
  verbose = FALSE
)$RNA

write.csv(
  data.frame(
    gene = rownames(average_by_tissue_celltype),
    as.matrix(average_by_tissue_celltype),
    check.names = FALSE
  ),
  file.path(OUT_DIR, "genes_by_tissue_and_cell_type.csv"),
  row.names = FALSE
)

# ============================================================
# Step 19B.6：按样本计算平均表达
#
# Rep1和Rep2分别保留，可用于检查同一组织两个重复的整体表达。
# ============================================================

average_by_sample <- AverageExpression(
  alldata,
  assays = "RNA",
  layer = "data",
  group.by = "sample",
  return.seurat = FALSE,
  verbose = FALSE
)$RNA

write.csv(
  data.frame(
    gene = rownames(average_by_sample),
    as.matrix(average_by_sample),
    check.names = FALSE
  ),
  file.path(OUT_DIR, "genes_by_sample.csv"),
  row.names = FALSE
)

# ============================================================
# Step 19B.7：按“样本 + 细胞类型”计算平均表达
#
# 这是比较同一细胞类型Rep1和Rep2一致性时最有用的表。
# ============================================================

average_by_sample_celltype <- AverageExpression(
  alldata,
  assays = "RNA",
  layer = "data",
  group.by = c("sample", "cell_type"),
  return.seurat = FALSE,
  verbose = FALSE
)$RNA

write.csv(
  data.frame(
    gene = rownames(average_by_sample_celltype),
    as.matrix(average_by_sample_celltype),
    check.names = FALSE
  ),
  file.path(OUT_DIR, "genes_by_sample_and_cell_type.csv"),
  row.names = FALSE
)

# ============================================================
# Step 19B.8：保存RDS列表和输出摘要
#
# RDS保留矩阵结构和行列名称，方便后续在R中直接读取。
# ============================================================

average_expression_list <- list(
  tissue = average_by_tissue,
  cell_type = average_by_cell_type,
  tissue_and_cell_type = average_by_tissue_celltype,
  sample = average_by_sample,
  sample_and_cell_type = average_by_sample_celltype
)

saveRDS(
  average_expression_list,
  file.path(OUT_DIR, "average_expression_list.rds")
)

output_summary <- data.frame(
  table_name = names(average_expression_list),
  genes = vapply(average_expression_list, nrow, numeric(1)),
  groups = vapply(average_expression_list, ncol, numeric(1)),
  stringsAsFactors = FALSE
)

write.csv(
  output_summary,
  file.path(OUT_DIR, "average_expression_summary.csv"),
  row.names = FALSE
)

print(output_summary)
cat("\nStep19B完成，结果保存在：", OUT_DIR, "\n")
