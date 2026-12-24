# ============================================================
# Step 19（参考对照）：作者公开 Seurat 对象的 8 器官 hdWGCNA
#
# 【注意】这不是当前项目的主分析脚本。
# 本脚本只用于直接分析作者发布的 GSE232863_scRNA_omics.Rds，
# 便于复现作者对象或与自己的重新分析结果进行比较。
#
# 当前项目的主分析脚本是：
# Step19_hdWGCNA_ARC_raw_author_annotations.R
# 该主脚本使用“自己的 Cell Ranger ARC raw counts + 作者细胞注释”。
#
# 两个脚本虽然采用相似的 hdWGCNA 流程，但表达矩阵来源不同：
#   本脚本：作者 RDS 中已经保存的 RNA counts、RNA data 和 PCA。
#   主脚本：自己重新读取的 ARC raw counts，并重新计算标准化、PCA 和 UMAP。
#
# 本脚本的结果单独保存到 step19_hdwgcna_author_obj，
# 不要把它当作 step19_hdwgcna_author_arc_raw 的主分析结果。
#
# 保存全部 RNA 基因表达、metacell 表达、建网矩阵和模块结果。
# 此脚本使用作者 obj，不读取本轮 Step 13–15 的对象。
# ============================================================

rm(list = ls())
library(Seurat)
library(Signac)     # 作者对象包含 ChromatinAssay，加载其类定义。
library(hdWGCNA)
library(WGCNA)
library(Matrix)
library(ggplot2)
library(patchwork)

set.seed(1)
THREADS <- 3        # 不超过当前作业申请的 CPU 数。
if (THREADS > 1) WGCNA::enableWGCNAThreads(nThreads = THREADS)

ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"

# 输入是作者公开的最终 Seurat 对象，不是自己的 Step 14 annotated_list.rds。
INPUT <- file.path(ROOT, "zuozhe/GSE232863_scRNA_omics.Rds")

# 使用独立输出目录，避免与自己的 ARC raw 主分析结果混淆或互相覆盖。
OUT_DIR <- file.path(ROOT, "results/analysis_2026/step19_hdwgcna_author_obj")
EXPR_DIR <- file.path(OUT_DIR, "expression_matrices")
MODULE_DIR <- file.path(OUT_DIR, "module_expression")
TABLE_DIR <- file.path(OUT_DIR, "tables")
PLOT_DIR <- file.path(OUT_DIR, "plots")
for (folder in c(OUT_DIR, EXPR_DIR, MODULE_DIR, TABLE_DIR, PLOT_DIR)) {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
}
# TOM 使用相对路径；hdWGCNA 将当前目录拼接到其文件路径中。
setwd(OUT_DIR)

# 作者 tissue 原名：Root=根，ST=茎，leaf=叶，Flag=旗叶，
# SAM=茎尖，Bud=分蘖芽，SP=幼穗 SP8，Seed=种子。
organs <- c("Root", "ST", "leaf", "Flag", "SAM", "Bud", "SP", "Seed")
WGCNA_NAME <- "author_eight_organs"
DIMS <- 1:30
K <- 25
MIN_CELLS <- 100
MAX_SHARED <- 10
FRACTION <- 0.05
SOFT_POWER <- NULL  # NULL：根据本次数据选择；也可手动填写，如 9。

# ============================================================
# Step 19.1：读取作者对象，沿用已保存的 RNA 表达和 PCA
# UpdateSeuratObject 更新兼容结构，不重新质控、标准化或聚类。
# ============================================================

obj <- readRDS(INPUT)
obj <- UpdateSeuratObject(obj)
DefaultAssay(obj) <- "RNA"
if (!all(c("tissue", "sample") %in% colnames(obj[[]]))) {
  stop("作者对象缺少 tissue 或 sample 列")
}
if (anyNA(obj$tissue) || anyNA(obj$sample) ||
    !setequal(unique(as.character(obj$tissue)), organs)) {
  stop("tissue 应包含作者的 8 个器官，且 tissue、sample 不能有 NA")
}
if (!all(c("counts", "data") %in% Layers(obj[["RNA"]])) ||
    !"pca" %in% Reductions(obj) ||
    ncol(Embeddings(obj, "pca")) < max(DIMS)) {
  stop("需要完整 RNA counts、data，以及至少 30 维的已有 PCA")
}
print(obj)
print(table(obj$tissue, obj$sample))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
saveRDS(obj@commands, file.path(TABLE_DIR, "author_processing_commands.rds"))

# ============================================================
# Step 19.2：先保存全部单细胞 RNA 基因表达
# counts：作者对象中保存的 RNA 计数。
# data：作者已经用 LogNormalize 得到的 log1p 标准化表达。
# RDS 保留矩阵存储类型、基因名和细胞名，不转为巨大普通矩阵。
# ============================================================

rna_counts <- LayerData(obj, assay = "RNA", layer = "counts")
rna_data <- LayerData(obj, assay = "RNA", layer = "data")
stopifnot(
  identical(rownames(rna_counts), rownames(rna_data)),
  identical(colnames(rna_counts), colnames(rna_data)),
  identical(colnames(rna_counts), colnames(obj))
)
all_genes <- rownames(rna_counts)
saveRDS(rna_counts, file.path(EXPR_DIR, "single_cell_counts_all_genes.rds"))
saveRDS(rna_data, file.path(EXPR_DIR, "single_cell_data_all_genes.rds"))

# 作者已有的 scale.data 通常仅含 2000 个高变基因；原样另存。
# 它不是全部基因表达，也不是本次建网输入。
if ("scale.data" %in% Layers(obj[["RNA"]])) {
  saveRDS(LayerData(obj, assay = "RNA", layer = "scale.data"),
          file.path(EXPR_DIR, "single_cell_scale_data_existing.rds"))
}
write.csv(
  data.frame(cell = rownames(obj[[]]), obj[[]], check.names = FALSE),
  file.path(TABLE_DIR, "single_cell_metadata.csv"), row.names = FALSE
)

# 全部基因按器官、样本汇总为较小的 CSV，便于直接查看。
# AverageExpression(data) 先还原为非对数标准化值，再求细胞均值。
# 以下输出不是原始 counts，也不是 pseudobulk 求和计数。
for (group_column in c("tissue", "sample")) {
  avg <- AverageExpression(
    obj, assays = "RNA", features = all_genes, layer = "data",
    group.by = group_column, return.seurat = FALSE, verbose = FALSE
  )$RNA
  write.csv(
    data.frame(gene = rownames(avg), as.matrix(avg), check.names = FALSE),
    file.path(EXPR_DIR, paste0("all_genes_mean_normalized_by_", group_column, ".csv")),
    row.names = FALSE
  )
}

# ============================================================
# Step 19.3：选择建网基因，生成并标准化 metacells
# 至少在一个器官中有 5% 的细胞表达，才列入候选建网基因。
# 这个筛选不删除 obj 中的基因，也不影响全部基因矩阵的保存。
# 每个器官、每个重复单独生成 metacells，避免跨重复混合。
# ============================================================

obj <- SetupForWGCNA(
  obj, wgcna_name = WGCNA_NAME, assay = "RNA",
  gene_select = "fraction", fraction = FRACTION, group.by = "tissue"
)
selected_genes <- GetWGCNAGenes(obj)
obj <- MetacellsByGroups(
  obj, group.by = c("tissue", "sample"), ident.group = "tissue",
  reduction = "pca", dims = DIMS, assay = "RNA", layer = "counts",
  k = K, min_cells = MIN_CELLS, max_shared = MAX_SHARED, mode = "average"
)
obj <- NormalizeMetacells(
  obj, assay = "RNA", normalization.method = "LogNormalize", scale.factor = 10000
)
metacells <- GetMetacellObject(obj)
if (!setequal(unique(as.character(obj$sample)), unique(as.character(metacells$sample)))) {
  stop("有样本未生成 metacells，请检查样本细胞数及 metacell 参数")
}
mc_counts <- LayerData(metacells, assay = "RNA", layer = "counts")
mc_data <- LayerData(metacells, assay = "RNA", layer = "data")
stopifnot(
  setequal(all_genes, rownames(mc_counts)),
  identical(rownames(mc_counts), rownames(mc_data)),
  identical(colnames(mc_counts), colnames(mc_data))
)
saveRDS(mc_counts, file.path(EXPR_DIR, "metacell_counts_all_genes.rds"))
saveRDS(mc_data, file.path(EXPR_DIR, "metacell_data_all_genes.rds"))
saveRDS(metacells, file.path(OUT_DIR, "metacells.rds"))
write.csv(
  data.frame(metacell = rownames(metacells[[]]), metacells[[]], check.names = FALSE),
  file.path(TABLE_DIR, "metacell_metadata.csv"), row.names = FALSE
)
print(table(metacells$tissue, metacells$sample))

# ============================================================
# Step 19.4：保存实际建网表达矩阵
# SetDatExpr 将候选基因的 metacell data 转为“metacells × 基因”。
# 它还会剔除不适合相关分析的基因，例如在所用 metacells 中无变异。
# ============================================================

obj <- SetDatExpr(
  obj, group.by = "tissue", group_name = organs,
  use_metacells = TRUE, assay = "RNA", layer = "data"
)
datExpr <- GetDatExpr(obj)
network_genes <- colnames(datExpr)
stopifnot(all(rownames(datExpr) %in% colnames(mc_data)))
saveRDS(datExpr, file.path(EXPR_DIR, "network_datExpr_metacells_by_genes.rds"))
saveRDS(mc_data[network_genes, rownames(datExpr), drop = FALSE],
        file.path(EXPR_DIR, "network_data_genes_by_metacells.rds"))
gene_status <- data.frame(
  gene = all_genes, selected_for_network = all_genes %in% selected_genes,
  used_in_network = all_genes %in% network_genes
)
write.csv(gene_status, file.path(TABLE_DIR, "all_genes_network_status.csv"), row.names = FALSE)

# ============================================================
# Step 19.5：评估 soft power，构建 signed 网络并识别模块
# 评估和建网都使用 bicor；模块数量由数据决定。
# 自动选择是启发式：Power >= 3、R² >= 0.8、斜率为负的最小 Power。
# 没有满足条件的值时，先查看保存的图，再手动填写 SOFT_POWER。
# ============================================================

obj <- TestSoftPowers(obj, networkType = "signed", corFnc = "bicor")
power_table <- GetPowerTable(obj)
write.csv(power_table, file.path(TABLE_DIR, "soft_power_table.csv"), row.names = FALSE)
ggsave(
  file.path(PLOT_DIR, "soft_power.pdf"),
  plot = wrap_plots(PlotSoftPowers(obj), ncol = 2), width = 12, height = 9
)
saveRDS(obj, file.path(OUT_DIR, "author_before_network.rds"))
if (is.null(SOFT_POWER)) {
  eligible <- with(power_table,
    is.finite(SFT.R.sq) & is.finite(slope) & Power >= 3 & SFT.R.sq >= 0.8 & slope < 0
  )
  if (!any(eligible)) stop("请查看 soft_power.pdf，手动选择 SOFT_POWER 后继续 Step 19.5")
  SOFT_POWER <- min(power_table$Power[eligible])
}
cat("\n本次 SOFT_POWER =", SOFT_POWER, "\n")
obj <- ConstructNetwork(
  obj, soft_power = SOFT_POWER, networkType = "signed", corType = "bicor",
  minModuleSize = 50, randomSeed = 1,
  tom_outdir = "TOM",
  tom_name = paste0(WGCNA_NAME, "_power", SOFT_POWER), overwrite_tom = TRUE
)
saveRDS(obj, file.path(OUT_DIR, "author_after_network.rds"))
pdf(file.path(PLOT_DIR, "module_dendrogram.pdf"), width = 12, height = 7)
PlotDendrogram(obj, main = "Author 8 organs | hdWGCNA modules")
dev.off()

# ============================================================
# Step 19.6：模块特征值、kME 和核心基因
# ModuleEigengenes 内部按模块进行 ScaleData 和 PCA，得到单细胞 MEs。
# 全局器官网络保留器官差异，group.by.vars = NULL 不做 Harmony。
# kME 为 RNA data 与 MEs 的 Pearson 相关，不是基因表达量。
# reassign_modules = FALSE：保留建网时的模块归属。
# ============================================================

obj <- ModuleEigengenes(obj, assay = "RNA", group.by.vars = NULL, verbose = FALSE)
obj <- ModuleConnectivity(
  obj, group.by = "tissue", group_name = organs,
  assay = "RNA", layer = "data", harmonized = FALSE,
  corFnc = "cor", corOptions = "use='p'", sparse = TRUE, reassign_modules = FALSE
)
modules <- GetModules(obj)
MEs <- GetMEs(obj, harmonized = FALSE)
real_modules <- setdiff(unique(as.character(modules$module)), "grey")
hub_genes <- data.frame(gene_name = character(), module = character(), kME = numeric())
if (length(real_modules) > 0) {
  hub_genes <- GetHubGenes(obj, n_hubs = 10, mods = real_modules)
}
write.csv(modules, file.path(TABLE_DIR, "module_genes_and_kME.csv"), row.names = FALSE)
write.csv(hub_genes, file.path(TABLE_DIR, "top10_hub_genes.csv"), row.names = FALSE)
saveRDS(MEs, file.path(EXPR_DIR, "module_eigengenes_cells_by_modules.rds"))
write.csv(
  data.frame(cell = rownames(MEs), MEs, check.names = FALSE),
  file.path(EXPR_DIR, "module_eigengenes_cells_by_modules.csv"), row.names = FALSE
)
gene_status$module <- as.character(modules$module[match(all_genes, modules$gene_name)])
write.csv(gene_status, file.path(TABLE_DIR, "all_genes_network_status.csv"), row.names = FALSE)

# 主要矩阵的维度说明；所有 RDS 自身也保存行名、列名。
matrix_manifest <- data.frame(
  file = c("single_cell_counts_all_genes.rds", "single_cell_data_all_genes.rds",
           "metacell_counts_all_genes.rds", "metacell_data_all_genes.rds",
           "network_datExpr_metacells_by_genes.rds", "network_data_genes_by_metacells.rds",
           "module_eigengenes_cells_by_modules.rds"),
  n_rows = c(nrow(rna_counts), nrow(rna_data), nrow(mc_counts), nrow(mc_data),
             nrow(datExpr), ncol(datExpr), nrow(MEs)),
  n_columns = c(ncol(rna_counts), ncol(rna_data), ncol(mc_counts), ncol(mc_data),
                ncol(datExpr), nrow(datExpr), ncol(MEs)),
  rows = c(rep("gene", 4), "metacell", "gene", "cell"),
  columns = c("cell", "cell", "metacell", "metacell", "gene", "metacell", "module")
)
write.csv(matrix_manifest, file.path(TABLE_DIR, "matrix_manifest.csv"), row.names = FALSE)

# ============================================================
# Step 19.7：逐模块保存所有成员基因的表达矩阵，不只保存 hub genes
# 每个 RDS 包含 4 个矩阵，全部为“基因 × 细胞/metacells”。
# grey 也保存，但 grey 表示未分配基因，不是一个生物学模块。
# ============================================================

for (module_name in unique(as.character(modules$module))) {
  genes <- as.character(modules$gene_name[modules$module == module_name])
  module_expression <- list(
    single_cell_counts = rna_counts[genes, , drop = FALSE],
    single_cell_data = rna_data[genes, , drop = FALSE],
    metacell_counts = mc_counts[genes, , drop = FALSE],
    metacell_data = mc_data[genes, , drop = FALSE]
  )
  saveRDS(module_expression, file.path(MODULE_DIR, paste0(module_name, "_expression.rds")))
}

# ============================================================
# Step 19.8：保存最终对象、参数和模块展示图
# 原有 UMAP 仅用于展示；网络从 metacell RNA data 构建。
# ============================================================

saveRDS(obj, file.path(OUT_DIR, "author_8_organs_hdwgcna.rds"))
saveRDS(list(
  input = INPUT, organs = organs, assay = "RNA", dims = DIMS,
  k = K, min_cells = MIN_CELLS, max_shared = MAX_SHARED,
  metacell_mode = "average", fraction = FRACTION, gene_selection_group = "tissue",
  soft_power = SOFT_POWER, networkType = "signed", corType = "bicor",
  minModuleSize = 50, harmony = FALSE, kME = "Pearson", reassign_modules = FALSE,
  seed = 1, threads = THREADS
), file.path(TABLE_DIR, "analysis_parameters.rds"))
if (length(real_modules) > 0) {
  ggsave(
    file.path(PLOT_DIR, "module_kME_and_hubs.pdf"),
    plot = PlotKMEs(obj, n_hubs = 10, ncol = 3),
    width = 15, height = 4 * ceiling(length(real_modules) / 3), limitsize = FALSE
  )
  if ("umap" %in% Reductions(obj)) {
    module_plots <- ModuleFeaturePlot(obj, features = "MEs", reduction = "umap", raster = TRUE)
    ggsave(
      file.path(PLOT_DIR, "module_activity_UMAP.pdf"),
      plot = wrap_plots(module_plots, ncol = 3),
      width = 15, height = 4 * ceiling(length(real_modules) / 3), limitsize = FALSE
    )
  }
}
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
cat("\n全部结果已保存：", OUT_DIR, "\n", sep = "")
print(table(modules$module))
