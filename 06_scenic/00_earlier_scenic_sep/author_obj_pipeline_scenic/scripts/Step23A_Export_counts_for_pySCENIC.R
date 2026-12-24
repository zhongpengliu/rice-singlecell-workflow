# ============================================================
# Step 23A：导出pySCENIC需要的单细胞原始RNA计数
# 输入：Step19保存的“基因 × 细胞”RNA counts稀疏矩阵
# 输出：Matrix Market矩阵、基因名、细胞名和作者细胞注释
# ============================================================

rm(list = ls())
library(Matrix)

# Step 23A.1：路径和参数
ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"
STEP19_DIR <- file.path(
  ROOT, "results/analysis_2026/step19_hdwgcna_author_arc_raw"
)
INPUT_COUNTS <- file.path(
  STEP19_DIR, "expression_matrices/single_cell_RNA_counts_all_genes.rds"
)
INPUT_METADATA <- file.path(
  STEP19_DIR, "tables/single_cell_metadata.csv"
)
OUT_DIR <- file.path(
  ROOT, "scenic/input"
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# 至少在3个细胞中检测到才进入SCENIC；设为1可只删除全零基因。
# 只影响本步骤的输入副本，不修改Step19对象或原始RDS。
MIN_DETECTED_CELLS <- 3L

# Step 23A.2：读取并检查输入
counts <- readRDS(INPUT_COUNTS)
metadata <- read.csv(INPUT_METADATA, check.names = FALSE, stringsAsFactors = FALSE)

if (!inherits(counts, "sparseMatrix")) counts <- as(counts, "dgCMatrix")
if (!"cell_id" %in% colnames(metadata)) {
  stop("single_cell_metadata.csv中缺少cell_id列")
}
if (anyDuplicated(rownames(counts))) stop("表达矩阵存在重复基因名")
if (anyDuplicated(colnames(counts))) stop("表达矩阵存在重复细胞名")
if (!setequal(colnames(counts), metadata$cell_id)) {
  stop("表达矩阵与metadata的细胞集合不一致")
}

metadata <- metadata[match(colnames(counts), metadata$cell_id), , drop = FALSE]
stopifnot(identical(colnames(counts), metadata$cell_id))
if (length(counts@x) > 0 && (any(!is.finite(counts@x)) || any(counts@x < 0))) {
  stop("RNA counts存在负值或非有限值")
}

# Step 23A.3：删除几乎没有网络信息的基因
detected_cells <- Matrix::rowSums(counts > 0)
total_umi <- Matrix::rowSums(counts)
keep <- detected_cells >= MIN_DETECTED_CELLS & total_umi > 0

gene_summary <- data.frame(
  gene = rownames(counts),
  detected_cells = as.integer(detected_cells),
  total_UMI = as.numeric(total_umi),
  retained_for_SCENIC = keep,
  stringsAsFactors = FALSE
)
write.csv(gene_summary, file.path(OUT_DIR, "gene_filter_summary.csv"), row.names = FALSE)

counts <- counts[keep, , drop = FALSE]
if (nrow(counts) == 0L) stop("过滤后没有可用于SCENIC的基因")
cat("原始基因数：", nrow(gene_summary), "\n")
cat("保留基因数：", nrow(counts), "\n")
cat("细胞数：", ncol(counts), "\n")

# Step 23A.4：导出稀疏矩阵及行列名称
# Matrix Market不保存行列名称，所以基因名和细胞名必须分别保存。
matrix_file <- file.path(OUT_DIR, "rice_SCENIC_counts_genes_by_cells.mtx")
Matrix::writeMM(counts, matrix_file)
writeLines(rownames(counts), file.path(OUT_DIR, "rice_SCENIC_genes.txt"))
writeLines(colnames(counts), file.path(OUT_DIR, "rice_SCENIC_cells.txt"))

required_metadata <- c("cell_id", "sample", "tissue", "cell_type", "author_cell_id")
missing_metadata <- setdiff(required_metadata, colnames(metadata))
if (length(missing_metadata) > 0L) {
  stop("metadata缺少字段：", paste(missing_metadata, collapse = ", "))
}
write.csv(
  metadata[, required_metadata, drop = FALSE],
  file.path(OUT_DIR, "rice_SCENIC_cell_metadata.csv"),
  row.names = FALSE
)

# 压缩大矩阵；Step23B可以直接读取.mtx.gz。
gzip_status <- system2("gzip", c("-f", matrix_file))
if (gzip_status != 0L) stop("gzip压缩失败")

saveRDS(
  list(
    input_counts = INPUT_COUNTS,
    input_metadata = INPUT_METADATA,
    min_detected_cells = MIN_DETECTED_CELLS,
    genes_before = nrow(gene_summary),
    genes_after = nrow(counts),
    cells = ncol(counts)
  ),
  file.path(OUT_DIR, "Step23A_parameters.rds")
)
cat("\nStep23A完成，结果保存在：", OUT_DIR, "\n")
