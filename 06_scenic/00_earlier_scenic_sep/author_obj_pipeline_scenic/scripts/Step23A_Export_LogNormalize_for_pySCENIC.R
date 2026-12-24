# ============================================================
# Step 23A：导出论文方法所需的LogNormalize单细胞表达矩阵
#
# 输入：Step19保存的RNA data（基因 × 单细胞）和细胞metadata
# 输出：Matrix Market稀疏矩阵、基因名、细胞名和作者注释
# ============================================================

rm(list = ls())
library(Matrix)

# Step 23A.1：路径和参数
ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"
STEP19_DIR <- file.path(
  ROOT, "results/analysis_2026/step19_hdwgcna_author_arc_raw"
)
INPUT_EXPRESSION <- file.path(
  STEP19_DIR, "expression_matrices/single_cell_RNA_data_all_genes.rds"
)
INPUT_METADATA <- file.path(
  STEP19_DIR, "tables/single_cell_metadata.csv"
)
OUT_DIR <- file.path(
  ROOT, "scenic/input"
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# 只删除几乎没有网络信息的基因。这个过滤是本流程的实用设置，
# 不是论文Methods明确报告的参数；不会修改Step19原始文件。
MIN_DETECTED_CELLS <- 3L

# Step 23A.2：读取并检查输入
expression <- readRDS(INPUT_EXPRESSION)
metadata <- read.csv(
  INPUT_METADATA, check.names = FALSE, stringsAsFactors = FALSE
)

if (!inherits(expression, "sparseMatrix")) {
  expression <- as(expression, "dgCMatrix")
}
if (!"cell_id" %in% colnames(metadata)) {
  stop("single_cell_metadata.csv中缺少cell_id列")
}
if (anyDuplicated(rownames(expression))) stop("表达矩阵存在重复基因名")
if (anyDuplicated(colnames(expression))) stop("表达矩阵存在重复细胞名")
if (anyDuplicated(metadata$cell_id)) stop("metadata存在重复cell_id")
if (!setequal(colnames(expression), metadata$cell_id)) {
  stop("表达矩阵与metadata的细胞集合不一致")
}

metadata <- metadata[match(colnames(expression), metadata$cell_id), , drop = FALSE]
stopifnot(identical(colnames(expression), metadata$cell_id))
if (length(expression@x) > 0L &&
    (any(!is.finite(expression@x)) || any(expression@x < 0))) {
  stop("RNA data存在负值或非有限值，不符合LogNormalize表达特征")
}

# Step 23A.3：记录并过滤低检出基因
detected_cells <- Matrix::rowSums(expression > 0)
total_expression <- Matrix::rowSums(expression)
keep <- detected_cells >= MIN_DETECTED_CELLS & total_expression > 0

gene_summary <- data.frame(
  gene = rownames(expression),
  detected_cells = as.integer(detected_cells),
  total_normalized_expression = as.numeric(total_expression),
  retained_for_SCENIC = keep,
  stringsAsFactors = FALSE
)
write.csv(
  gene_summary,
  file.path(OUT_DIR, "gene_filter_summary.csv"),
  row.names = FALSE
)

expression <- expression[keep, , drop = FALSE]
if (nrow(expression) == 0L) stop("过滤后没有可用于SCENIC的基因")

cat("原始基因数：", nrow(gene_summary), "\n")
cat("保留基因数：", nrow(expression), "\n")
cat("细胞数：", ncol(expression), "\n")

# Step 23A.4：导出稀疏矩阵及行列名称
# Matrix Market不保存名称，因此基因名和细胞名必须分别保存。
matrix_file <- file.path(
  OUT_DIR, "rice_SCENIC_expression_genes_by_cells.mtx"
)
Matrix::writeMM(expression, matrix_file)
writeLines(rownames(expression), file.path(OUT_DIR, "rice_SCENIC_genes.txt"))
writeLines(colnames(expression), file.path(OUT_DIR, "rice_SCENIC_cells.txt"))

required_metadata <- c(
  "cell_id", "sample", "tissue", "cell_type", "author_cell_id"
)
missing_metadata <- setdiff(required_metadata, colnames(metadata))
if (length(missing_metadata) > 0L) {
  stop("metadata缺少字段：", paste(missing_metadata, collapse = ", "))
}
write.csv(
  metadata[, required_metadata, drop = FALSE],
  file.path(OUT_DIR, "rice_SCENIC_cell_metadata.csv"),
  row.names = FALSE
)

gzip_status <- system2("gzip", c("-f", matrix_file))
if (gzip_status != 0L) stop("gzip压缩失败")

saveRDS(
  list(
    method = "RNA LogNormalize",
    scale_factor = 10000,
    source = INPUT_EXPRESSION,
    metadata = INPUT_METADATA,
    min_detected_cells = MIN_DETECTED_CELLS,
    genes_before = nrow(gene_summary),
    genes_after = nrow(expression),
    cells = ncol(expression)
  ),
  file.path(OUT_DIR, "Step23A_parameters.rds")
)

cat("\nStep23A完成，结果保存在：", OUT_DIR, "\n")
