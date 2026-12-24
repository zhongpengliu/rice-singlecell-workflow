# ============================================================
# Step 19C.00：读取并检查所有公共输入
#
# 这个文件只做“准备工作”，不做统计检验。
# 后面6个分析模块都会使用这里建立的对象。
#
# 运行完成后，最重要的对象是：
# alldata       ：Step19最终Seurat对象。
# metadata      ：每个细胞的样本、组织和细胞类型。
# MEs           ：细胞 × 模块，未经Harmony校正。
# hMEs          ：细胞 × 模块，经过Harmony校正。
# sample_MEs    ：Rep样本 × 模块，样本内细胞MEs均值。
# sample_hMEs   ：Rep样本 × 模块，样本内细胞hMEs均值。
# modules_MEs   ：MEs分支的基因、模块及kME表。
# modules_hMEs  ：hMEs分支的基因、模块及kME表。
# marker_table  ：作者用于注释的marker表。
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(hdWGCNA)
})

set.seed(1)

# ------------------------------------------------------------
# 1. 项目路径
# ------------------------------------------------------------

# 总入口已经定义ROOT。
# 如果你在RStudio中单独运行本文件，则在这里自动补上默认路径。
if (!exists("ROOT")) {
  ROOT <- Sys.getenv(
    "RICE_ATLAS_ROOT",
    unset = "/public/home/liuzhongpeng/rice_singlecell_atlas"
  )
}

STEP19_DIR <- file.path(
  ROOT,
  "results/analysis_2026/step19_hdwgcna_author_arc_raw"
)

INPUT_RDS <- file.path(
  STEP19_DIR,
  "eight_organs_hdwgcna.rds"
)

ME_RDS <- file.path(
  STEP19_DIR,
  "expression_matrices/module_eigengenes_MEs_cells_by_modules.rds"
)

HME_RDS <- file.path(
  STEP19_DIR,
  "expression_matrices/module_eigengenes_hMEs_cells_by_modules.rds"
)

DUAL_KME_RDS <- file.path(
  STEP19_DIR,
  "tables/dual_kME_results_MEs_and_hMEs.rds"
)

MARKER_RDS <- file.path(
  ROOT,
  "results/step15_author_markers/author_markers.rds"
)

# 可选性状文件：
# 第一列为sample，其余列为要与模块关联的数值型性状。
# 文件不存在也可以运行，01模块会自动使用组织0/1变量。
TRAIT_FILE <- file.path(
  ROOT,
  "metadata/step19c_sample_traits.csv"
)

# ------------------------------------------------------------
# 2. 输出路径
# ------------------------------------------------------------

OUT_DIR <- file.path(
  STEP19_DIR,
  "downstream_step19C"
)

TRAIT_DIR <- file.path(OUT_DIR, "01_module_trait")
MARKER_DIR <- file.path(OUT_DIR, "02_marker")
GO_DIR <- file.path(OUT_DIR, "03_GO_Slim")
KEGG_DIR <- file.path(OUT_DIR, "04_KEGG")
SAMPLE_DME_DIR <- file.path(OUT_DIR, "05_sample_DME")
CELL_DME_DIR <- file.path(OUT_DIR, "06_cell_DME")

# 目录编号与模块编号完全一致，看到编号即可找到对应结果。
output_directories <- c(
  OUT_DIR,
  TRAIT_DIR,
  MARKER_DIR,
  GO_DIR,
  KEGG_DIR,
  SAMPLE_DME_DIR,
  CELL_DME_DIR
)

for (path in output_directories) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
}

# ------------------------------------------------------------
# 3. 公共参数
# ------------------------------------------------------------

WGCNA_NAME <- "eight_organs_arc_raw"

ORGANS <- c(
  "Culm",
  "Flag_Leaf",
  "Leaf",
  "Root",
  "SAM",
  "Tiller_Bud",
  "SP",
  "Spikelet"
)

P_ADJUST_CUTOFF <- 0.05
MIN_GS_SIZE <- 5L
MAX_GS_SIZE <- 500L
TOP_TERMS <- 10L

# TRUE：运行需要联网的KEGG富集。
# 若服务器无法访问KEGG，可改成FALSE；GO Slim仍然运行。
RUN_KEGG <- TRUE

# TRUE：除重复层面DME外，再运行hdWGCNA官方细胞水平DME。
# 细胞水平结果不建模Rep1/Rep2，只作为探索性结果。
RUN_CELL_DME <- TRUE

# ------------------------------------------------------------
# 4. 检查文件是否齐全
# ------------------------------------------------------------

input_files <- c(
  INPUT_RDS,
  ME_RDS,
  HME_RDS,
  DUAL_KME_RDS,
  MARKER_RDS
)

missing_files <- input_files[!file.exists(input_files)]

if (length(missing_files) > 0L) {
  stop(
    "缺少Step19C输入文件：",
    paste(missing_files, collapse = ", ")
  )
}

# ------------------------------------------------------------
# 5. 读取文件
# ------------------------------------------------------------

alldata <- readRDS(INPUT_RDS)

# MEs/hMEs均是“细胞在行、模块在列”。
MEs <- as.data.frame(
  readRDS(ME_RDS),
  check.names = FALSE
)

hMEs <- as.data.frame(
  readRDS(HME_RDS),
  check.names = FALSE
)

# dual_kME同时保存MEs和hMEs两套基因模块归属。
dual_kME <- readRDS(DUAL_KME_RDS)

# 作者marker来自Step15.1。
author_markers <- readRDS(MARKER_RDS)

# ------------------------------------------------------------
# 6. 检查外部文件是否属于同一次Step19运行
#
# 后面的重复层面分析读取外部MEs/hMEs文件，
# hdWGCNA::FindAllDMEs读取Seurat对象内部的MEs/hMEs。
# 所以必须确认两处数据完全相同，避免旧文件混入。
# ------------------------------------------------------------

if (is.null(alldata@misc[[WGCNA_NAME]])) {
  stop("最终对象中没有hdWGCNA实验：", WGCNA_NAME)
}

if (is.null(alldata@misc[[WGCNA_NAME]]$hMEs)) {
  stop("最终对象中没有hMEs，请重新完成Step19")
}

if (is.null(alldata@misc[[WGCNA_NAME]]$dual_kME_results)) {
  stop("最终对象中没有dual_kME_results，请重新完成Step19")
}

if (!isTRUE(all.equal(
  dual_kME,
  alldata@misc[[WGCNA_NAME]]$dual_kME_results,
  check.attributes = TRUE
))) {
  stop("外部dual_kME文件与最终Step19对象不一致")
}

object_MEs <- as.data.frame(
  GetMEs(
    alldata,
    harmonized = FALSE,
    wgcna_name = WGCNA_NAME
  ),
  check.names = FALSE
)

object_hMEs <- as.data.frame(
  GetMEs(
    alldata,
    harmonized = TRUE,
    wgcna_name = WGCNA_NAME
  ),
  check.names = FALSE
)

if (!isTRUE(all.equal(MEs, object_MEs, check.attributes = TRUE))) {
  stop("外部MEs文件与最终Step19对象内部的MEs不一致")
}

if (!isTRUE(all.equal(hMEs, object_hMEs, check.attributes = TRUE))) {
  stop("外部hMEs文件与最终Step19对象内部的hMEs不一致")
}

rm(object_MEs, object_hMEs)

# ------------------------------------------------------------
# 7. 检查并排列细胞metadata
# ------------------------------------------------------------

metadata <- alldata[[]]
required_metadata <- c("sample", "tissue", "cell_type")
missing_metadata <- setdiff(required_metadata, colnames(metadata))

if (length(missing_metadata) > 0L) {
  stop(
    "Step19对象缺少metadata列：",
    paste(missing_metadata, collapse = ", ")
  )
}

if (anyNA(metadata[, required_metadata, drop = FALSE])) {
  stop("sample、tissue或cell_type中存在NA")
}

if (!setequal(unique(as.character(metadata$tissue)), ORGANS)) {
  stop("对象中的tissue与预期8个器官不一致")
}

if (!setequal(rownames(MEs), rownames(metadata)) ||
    !setequal(rownames(hMEs), rownames(metadata))) {
  stop("MEs/hMEs中的细胞与Step19对象不一致")
}

# 让metadata和hMEs按照MEs的细胞顺序排列。
# 后面按行计算时，同一行始终代表同一个细胞。
metadata <- metadata[rownames(MEs), , drop = FALSE]
hMEs <- hMEs[rownames(MEs), , drop = FALSE]

# ------------------------------------------------------------
# 8. 提取两套模块表
# ------------------------------------------------------------

modules_MEs <- dual_kME$MEs$modules
modules_hMEs <- dual_kME$hMEs$modules

required_module_columns <- c("gene_name", "module", "color")

if (!all(required_module_columns %in% colnames(modules_MEs)) ||
    !all(required_module_columns %in% colnames(modules_hMEs))) {
  stop("模块表缺少gene_name、module或color列")
}

modules_MEs$module <- as.character(modules_MEs$module)
modules_hMEs$module <- as.character(modules_hMEs$module)

if (anyDuplicated(modules_MEs$gene_name) ||
    anyDuplicated(modules_hMEs$gene_name)) {
  stop("模块表中存在重复gene_name")
}

if (!setequal(modules_MEs$gene_name, modules_hMEs$gene_name)) {
  stop("MEs与hMEs模块表的建网基因背景不一致")
}

if (!setequal(colnames(MEs), colnames(hMEs))) {
  stop("MEs与hMEs的模块列不一致")
}

# 先检查完整矩阵，再去掉grey列。
# 这样即使异常值只出现在grey模块，也不会被悄悄忽略。
if (anyNA(MEs) || anyNA(hMEs) ||
    any(!is.finite(as.matrix(MEs))) ||
    any(!is.finite(as.matrix(hMEs)))) {
  stop("完整MEs或hMEs矩阵中存在NA、Inf或-Inf")
}

# grey代表没有分配到生物学模块的基因。
# grey可以保留在富集背景中，但不能作为要解释的模块。
real_modules <- setdiff(colnames(MEs), "grey")

if (length(real_modules) == 0L) {
  stop("没有可用于下游分析的非grey模块")
}

if (!setequal(real_modules, setdiff(unique(modules_MEs$module), "grey")) ||
    !setequal(real_modules, setdiff(unique(modules_hMEs$module), "grey"))) {
  stop("MEs/hMEs的模块列与dual_kME模块表不一致")
}

# 后续矩阵只保留真正模块，并使用相同列顺序。
MEs <- MEs[, real_modules, drop = FALSE]
hMEs <- hMEs[, real_modules, drop = FALSE]

# ------------------------------------------------------------
# 9. 准备样本层面的模块矩阵
#
# 单细胞不是生物学重复。
# 所以先在每个Rep样本内，对所有细胞的模块值取平均。
# 最终每个样本只有一行，每个模块只有一列。
# 这里平均的是“模块特征值”，不是把基因counts相加得到pseudobulk。
# 因此样本内不同细胞类型的比例仍会影响这个平均模块值。
# ------------------------------------------------------------

# 一个Rep样本只能属于一个器官。
# 如果同一个sample同时对应两个tissue，后面的样本层模型会失去明确含义。
sample_to_tissue <- unique(
  metadata[, c("sample", "tissue"), drop = FALSE]
)

if (anyDuplicated(as.character(sample_to_tissue$sample))) {
  stop("同一个sample对应了多个tissue，请检查Step14 metadata")
}

sample_MEs <- aggregate(
  MEs,
  by = list(
    sample = as.character(metadata$sample),
    tissue = as.character(metadata$tissue)
  ),
  FUN = mean
)

sample_hMEs <- aggregate(
  hMEs,
  by = list(
    sample = as.character(metadata$sample),
    tissue = as.character(metadata$tissue)
  ),
  FUN = mean
)

# 按预先定义的器官顺序排列，保证所有图顺序一致。
sample_MEs$tissue <- factor(sample_MEs$tissue, levels = ORGANS)
sample_MEs <- sample_MEs[
  order(sample_MEs$tissue, sample_MEs$sample),
]
sample_MEs$tissue <- as.character(sample_MEs$tissue)

# hMEs表按照MEs表的样本顺序排列。
sample_hMEs <- sample_hMEs[
  match(sample_MEs$sample, sample_hMEs$sample),
]

if (anyNA(sample_hMEs$sample) ||
    !identical(sample_MEs$sample, sample_hMEs$sample) ||
    !identical(sample_MEs$tissue, sample_hMEs$tissue)) {
  stop("sample_MEs与sample_hMEs的样本或器官顺序不一致")
}

# 当前设计要求每个器官正好有Rep1和Rep2。
replicate_counts <- table(sample_MEs$tissue)[ORGANS]

if (anyNA(replicate_counts) || any(replicate_counts != 2L)) {
  stop("每个器官应有Rep1和Rep2两个样本")
}

write.csv(
  sample_MEs,
  file.path(TRAIT_DIR, "sample_mean_MEs.csv"),
  row.names = FALSE
)

write.csv(
  sample_hMEs,
  file.path(TRAIT_DIR, "sample_mean_hMEs.csv"),
  row.names = FALSE
)

# 性状模板会列出16个样本。
# 用户只需把example_numeric_trait改成真实性状名并填写数值。
trait_template <- sample_MEs[, c("sample", "tissue")]
trait_template$example_numeric_trait <- NA_real_

write.csv(
  trait_template,
  file.path(TRAIT_DIR, "sample_traits_template.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 10. 提取作者marker表
# ------------------------------------------------------------

marker_table <- author_markers$marker_table
required_marker_columns <- c(
  "analysis_group",
  "celltype",
  "gene_seurat"
)

if (!all(required_marker_columns %in% colnames(marker_table))) {
  stop("作者marker表缺少analysis_group、celltype或gene_seurat列")
}

# Step19只分析8个器官，所以排除Spikelet_s3/s4/s6记录。
marker_table <- marker_table[
  marker_table$analysis_group %in% ORGANS,
  ,
  drop = FALSE
]

cat("\nStep19C公共输入准备完成：\n")
cat("细胞数：", nrow(MEs), "\n")
cat("Rep样本数：", nrow(sample_MEs), "\n")
cat("非grey模块数：", length(real_modules), "\n")
cat("作者marker记录数：", nrow(marker_table), "\n")
