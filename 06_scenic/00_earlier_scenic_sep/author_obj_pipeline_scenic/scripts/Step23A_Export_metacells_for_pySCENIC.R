# ============================================================
# Step 23A-M：为 pySCENIC 准备 metacell 表达矩阵（独立探索路线）
#
# 输入：Step19 建网前对象，含共同 PCA、RNA counts 和作者细胞类型注释。
# 输出：metacell 的 LogNormalize 表达、元信息和 Matrix Market 文件。
# 每个 metacell 只聚合相同 tissue + sample + cell_type 的近邻细胞。
# 不修改 Step19 保存的对象，也不覆盖单细胞版 scenic/input。
# ============================================================

library(Seurat)
library(hdWGCNA)
library(Matrix)

ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"
SCENIC <- file.path(ROOT, "scenic")
INPUT <- file.path(
  ROOT, "results/analysis_2026/step19_hdwgcna_author_arc_raw",
  "eight_organs_before_network.rds"
)
OUT <- file.path(SCENIC, "input_metacells")
DB <- file.path(
  SCENIC, "reference",
  "Rice_gene_tss_updown3k.genes_vs_motifs.rankings.feather"
)
FASTA <- file.path(SCENIC, "reference", "Rice_gene_tss_updown3k.fasta")
WGCNA_NAME <- "eight_organs_arc_raw"

K <- 10L                 # 每个 metacell 汇总 10 个近邻细胞。
MIN_CELLS <- 30L         # 少于 30 个细胞的分组不构建 metacell；见分组报告。
MAX_SHARED <- 5L         # 两个 metacells 最多共享 5 个原始细胞。
TARGET_METACELLS <- 200L # 每个分组最多生成 200 个 metacells。
MIN_DETECTED <- 5L       # 至少在 5 个 metacells 中表达，才进入 pySCENIC。
DIMS <- 1:30
set.seed(42)

# 只读取 FASTA 标题；建库转换脚本已核对这些标题与数据库基因 ID 一致。
read_fasta_ids <- function(path) {
  con <- file(path, open = "r")
  on.exit(close(con))
  ids <- character()
  repeat {
    lines <- readLines(con, n = 10000L, warn = FALSE)
    if (length(lines) == 0L) break
    headers <- lines[startsWith(lines, ">")]
    ids <- c(ids, sub("[[:space:]].*$", "", substring(headers, 2L)))
  }
  if (!length(ids) || anyDuplicated(ids)) stop("FASTA 基因 ID 为空或重复")
  ids
}

if (!file.exists(INPUT)) stop("缺少 Step19 对象：", INPUT)
if (!file.exists(DB)) stop("缺少基因版 rankings 数据库：", DB)
if (!file.exists(FASTA)) stop("缺少 TSS FASTA：", FASTA)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# 1. 读取单细胞对象和作者注释。
obj <- readRDS(INPUT)
meta <- obj[[]]
groups <- c("tissue", "sample", "cell_type")
if (!all(groups %in% colnames(meta))) stop("缺少 tissue、sample 或 cell_type")
if (anyNA(meta[, groups]) || any(meta[, groups] == "")) stop("分组信息有缺失")
if (any(grepl("#", as.matrix(meta[, groups])))) {
  stop("分组值不能包含 #：hdWGCNA 用它拼接分组名称")
}
if (!"pca" %in% Reductions(obj)) stop("Step19 对象没有 PCA")
if (!"counts" %in% Layers(obj[["RNA"]])) stop("Step19 对象没有 RNA counts")
if (max(DIMS) > ncol(Embeddings(obj, "pca"))) stop("PCA 维数少于 DIMS")

# 报告被 MIN_CELLS 排除的器官 × 重复 × 细胞类型。
group_count <- aggregate(
  rep(1L, nrow(meta)), meta[, groups, drop = FALSE], sum
)
names(group_count)[4] <- "n_cells"
group_count$eligible <- group_count$n_cells >= MIN_CELLS
write.csv(group_count, file.path(OUT, "group_cell_counts.csv"), row.names = FALSE)
cat("单细胞数：", ncol(obj), "\n")
cat("符合建 metacell 条件的分组：", sum(group_count$eligible), "/", nrow(group_count), "\n")
if (!any(group_count$eligible)) stop("没有分组达到 MIN_CELLS")

# 2. 在每个分组内用共同 PCA 寻找近邻，再平均 RNA 原始 counts。
# 这里不同细胞类型和不同重复不会被合进同一个 metacell。
obj <- MetacellsByGroups(
  obj, group.by = groups, ident.group = "cell_type",
  reduction = "pca", dims = DIMS,
  assay = "RNA", layer = "counts", mode = "average",
  k = K, min_cells = MIN_CELLS, max_shared = MAX_SHARED,
  target_metacells = TARGET_METACELLS,
  wgcna_name = WGCNA_NAME
)

# 3. 对 metacell 平均 counts 做 LogNormalize，生成 RNA data。
obj <- NormalizeMetacells(
  obj, wgcna_name = WGCNA_NAME, assay = "RNA",
  normalization.method = "LogNormalize", scale.factor = 10000,
  verbose = FALSE
)
mc <- GetMetacellObject(obj, wgcna_name = WGCNA_NAME)
rm(obj)
gc()
mc_meta <- mc[[]]
required <- c(groups, "cells_merged")
if (!all(required %in% colnames(mc_meta))) stop("metacell 元信息缺少分组或成员细胞")
stopifnot(identical(rownames(mc_meta), colnames(mc)))
cat("metacell 数：", ncol(mc), "\n")

# 4. 按教程过滤低表达基因，再只保留数据库包含的水稻基因。
expression <- LayerData(mc, assay = "RNA", layer = "data")
database_genes <- read_fasta_ids(FASTA)
detected <- Matrix::rowSums(expression > 0)
keep <- detected >= MIN_DETECTED & rownames(expression) %in% database_genes
cat("原有基因数：", nrow(expression), "\n")
cat("过滤后基因数：", sum(keep), "\n")
if (!any(keep)) stop("没有基因同时满足表达过滤和数据库 ID 匹配")
expression <- expression[keep, , drop = FALSE]

# 5. 保存可回查的 metacell 对象，以及供 Python 制作 loom 的稀疏矩阵。
saveRDS(mc, file.path(OUT, "metacells.rds"))
saveRDS(expression, file.path(OUT, "metacell_RNA_data_filtered.rds"))
writeLines(rownames(expression), file.path(OUT, "rice_SCENIC_metacell_genes.txt"))
writeLines(colnames(expression), file.path(OUT, "rice_SCENIC_metacell_ids.txt"))
write.csv(
  data.frame(metacell_id = colnames(mc), mc_meta[, required, drop = FALSE]),
  file.path(OUT, "rice_SCENIC_metacell_metadata.csv"), row.names = FALSE
)
matrix_file <- file.path(OUT, "rice_SCENIC_metacell_expression.mtx")
Matrix::writeMM(expression, matrix_file)
if (system2("gzip", c("-f", matrix_file)) != 0L) stop("矩阵 gzip 压缩失败")
cat("输出目录：", OUT, "\n")
