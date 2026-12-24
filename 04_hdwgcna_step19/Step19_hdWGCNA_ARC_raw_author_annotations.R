# ============================================================
# Step 19：自己的ARC raw表达 + 作者注释，构建8器官全局hdWGCNA网络
# 流程：合并RNA → 共同PCA/UMAP → metacells → 建网 → MEs/hMEs → kME/核心基因
# 保存全部RNA基因表达、metacell表达和实际建网矩阵。
# 此处的RNA counts来自你自己的数据，cell_type来自作者cluster_names。
# Step 19.9以后同时计算MEs与hMEs两套结果；hMEs分支沿用作者的做法，
# MEs分支作为未经Harmony校正的对照。前面的数据读取、共同RNA空间、
# 按tissue+sample构建metacells及soft power选择仍是本项目的v5设计。
# ============================================================

rm(list = ls())
library(Seurat)
library(hdWGCNA)
library(WGCNA)
library(ggplot2)
library(patchwork)
library(future)

options(Seurat.object.assay.version = "v5")
plan(sequential)
set.seed(1)

# Step 19.1：路径和参数，集中放在这里方便修改
ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"
INPUT <- file.path(
  ROOT, "results/analysis_2026/step14_merge_replicates_author_arc_raw/annotated_list.rds"
)
OUT_DIR <- file.path(ROOT, "results/analysis_2026/step19_hdwgcna_author_arc_raw")
EXPR_DIR <- file.path(OUT_DIR, "expression_matrices")
PLOT_DIR <- file.path(OUT_DIR, "plots")
TABLE_DIR <- file.path(OUT_DIR, "tables")
dir.create(EXPR_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
setwd(OUT_DIR) # hdWGCNA的TOM目录使用相对路径，统一放在结果目录。

organs <- c("Culm", "Flag_Leaf", "Leaf", "Root", "SAM", "Tiller_Bud", "SP", "Spikelet")
WGCNA_NAME <- "eight_organs_arc_raw"
THREADS <- 3L        # 不超过Slurm申请的CPU数；只控制WGCNA计算线程。
NFEATURES <- 3000L   # PCA使用的高变基因数，不是建网基因数。
DIMS <- 1:30        # metacells使用前30个PC寻找近邻。
FRACTION <- 0.05    # 至少在一个器官的5%细胞中表达，才作为候选建网基因。
K <- 25L           # 每个metacell聚合25个相近细胞。
MIN_CELLS <- 100L   # 每个tissue + sample分组至少100个细胞。
MAX_SHARED <- 10L   # 两个metacells最多共享10个原始细胞。
SOFT_POWER <- NULL  # NULL：按本次评估结果选取；也可查看图后手动填写。
MODULE_PREFIX <- "alldata-M" # 沿用作者命名：alldata-M1、alldata-M2……
if (THREADS > 1) WGCNA::enableWGCNAThreads(nThreads = THREADS)

# Step 19.2：读取8器官对象，提取RNA counts及所有细胞注释
group_list <- readRDS(INPUT)
if (!all(organs %in% names(group_list))) stop("输入列表缺少8器官，请检查names(group_list)")
rna_list <- list()

# 各器官已有的PCA/SCT是分别计算的；此处从RNA新建8器官共同空间。
# 小循环仅准备RNA对象，min.cells/min.features设0，不追加QC过滤。
for (organ in organs) {
  obj <- group_list[[organ]]
  metadata <- obj[[]]
  required <- c("sample", "cell_type", "author_cell_id", "nCount_RNA")
  if (!all(required %in% colnames(metadata))) stop(organ, " 缺少样本、作者注释或RNA计数字段")
  if (anyNA(metadata[, required]) || any(metadata$cell_type == "") ||
      any(metadata$nCount_RNA <= 0)) stop(organ, " 注释缺失或RNA总计数为0，请检查Step14")
  if (!setequal(unique(as.character(metadata$sample)), paste0(organ, c("_Rep1", "_Rep2")))) {
    stop(organ, " sample与预期两个重复不一致")
  }
  if (!"counts" %in% Layers(obj[["RNA"]])) stop(organ, " 缺少已合并的RNA counts")
  counts <- LayerData(obj, assay = "RNA", layer = "counts")
  stopifnot(identical(colnames(counts), rownames(metadata)))
  metadata$tissue <- organ
  metadata$analysis_group <- organ
  rna_list[[organ]] <- CreateSeuratObject(
    counts = counts, meta.data = metadata, project = organ,
    min.cells = 0, min.features = 0
  )
}
rm(group_list, obj, metadata, counts)
gc()

# Step13已经添加样本前缀，合并时继续使用原有细胞名。
all_cells <- unlist(lapply(rna_list, colnames), use.names = FALSE)
if (anyDuplicated(all_cells)) stop("不同器官出现同名细胞，请核对Step13样本前缀")
alldata <- merge(x = rna_list[[1]], y = rna_list[-1], merge.data = FALSE, merge.dr = FALSE)
alldata <- JoinLayers(alldata, assay = "RNA", layers = "counts", new = "counts")
DefaultAssay(alldata) <- "RNA"
Idents(alldata) <- "cell_type"
stopifnot(ncol(alldata) == length(all_cells))
rm(rna_list, all_cells)
gc()
print(table(alldata$tissue, alldata$sample))
author_reference <- alldata[[]][, c("author_cell_id", "cell_type"), drop = FALSE]

# Step 19.3：共同RNA降维空间，用于近邻搜索和模块展示
alldata <- NormalizeData(alldata, assay = "RNA", verbose = FALSE)
alldata <- FindVariableFeatures(alldata, assay = "RNA", nfeatures = NFEATURES, verbose = FALSE)
alldata <- ScaleData(alldata, assay = "RNA", features = VariableFeatures(alldata), verbose = FALSE)
alldata <- RunPCA(alldata, assay = "RNA", npcs = max(DIMS), seed.use = 1, verbose = FALSE)
alldata <- RunUMAP(
  alldata, reduction = "pca", dims = DIMS, umap.method = "uwot",
  metric = "cosine", seed.use = 1, verbose = FALSE
)
p_tissue <- DimPlot(alldata, group.by = "tissue") + ggtitle("8 organs")
p_sample <- DimPlot(alldata, group.by = "sample") + ggtitle("16 replicate samples")
ggsave(file.path(PLOT_DIR, "eight_organs_UMAP.pdf"), p_tissue | p_sample, width = 18, height = 7)

# Step 19.4：保存全部单细胞基因表达，不只保存高变基因或建网基因
# counts = 自己的原始计数；data = NormalizeData得到的log1p标准化表达。
# RDS保留稀疏矩阵及行列名称，行是基因，列是细胞。
saveRDS(LayerData(alldata, assay = "RNA", layer = "counts"),
        file.path(EXPR_DIR, "single_cell_RNA_counts_all_genes.rds"))
saveRDS(LayerData(alldata, assay = "RNA", layer = "data"),
        file.path(EXPR_DIR, "single_cell_RNA_data_all_genes.rds"))
write.csv(data.frame(cell_id = colnames(alldata), alldata[[]], check.names = FALSE),
          file.path(TABLE_DIR, "single_cell_metadata.csv"), row.names = FALSE)
# 另存较小的“基因 × 器官”表，便于直接查看；这是非对数标准化表达的细胞均值。
organ_expression <- AverageExpression(
  alldata, assays = "RNA", layer = "data", group.by = "tissue",
  return.seurat = FALSE, verbose = FALSE
)$RNA
write.csv(data.frame(gene = rownames(organ_expression), as.matrix(organ_expression), check.names = FALSE),
          file.path(EXPR_DIR, "all_genes_mean_normalized_by_tissue.csv"), row.names = FALSE)
rm(organ_expression)

# Step 19.5：选择候选建网基因，构建并标准化metacells #筛选基因，准备 WGCNA 实验
# group.by="tissue"：按器官判断5%表达比例，取各器官入选基因的并集。
# 只设置建网候选基因，不从alldata或上述全部基因矩阵中删除基因。
alldata <- SetupForWGCNA(
  alldata, wgcna_name = WGCNA_NAME, assay = "RNA",
  gene_select = "fraction", fraction = FRACTION, group.by = "tissue"
)

selected_genes <- GetWGCNAGenes(alldata)

# tissue + sample：在同器官、同重复内寻找近邻，Rep1/Rep2不会混入同一metacell。
# mode="average"：成员细胞的原始counts取平均，所以metacell counts可有小数。
# 构建元细胞：hdWGCNA 的核心一步
alldata <- MetacellsByGroups(
  alldata, group.by = c("tissue", "sample"), ident.group = "tissue",
  reduction = "pca", dims = DIMS, assay = "RNA", layer = "counts",
  k = K, min_cells = MIN_CELLS, max_shared = MAX_SHARED, mode = "average"
)
alldata <- NormalizeMetacells(
  alldata, assay = "RNA", normalization.method = "LogNormalize", scale.factor = 10000
)
metacells <- GetMetacellObject(alldata)
if (!setequal(unique(as.character(alldata$sample)), unique(as.character(metacells$sample)))) {
  stop("有样本未生成metacells，请检查样本细胞数和metacell参数")
}
print(table(metacells$tissue, metacells$sample))
saveRDS(metacells, file.path(OUT_DIR, "metacells.rds"))
saveRDS(LayerData(metacells, assay = "RNA", layer = "counts"),
        file.path(EXPR_DIR, "metacell_RNA_counts_all_genes.rds"))
saveRDS(LayerData(metacells, assay = "RNA", layer = "data"),
        file.path(EXPR_DIR, "metacell_RNA_data_all_genes.rds"))
write.csv(data.frame(metacell_id = colnames(metacells), metacells[[]], check.names = FALSE),
          file.path(TABLE_DIR, "metacell_metadata.csv"), row.names = FALSE)

# Step 19.6：指定实际建网表达矩阵
# 提取8器官metacells的RNA data，转换成“metacells × 基因”。
# SetDatExpr还会排除零方差等不适合相关分析的候选基因。
alldata <- SetDatExpr(
  alldata, group.by = "tissue", group_name = organs,
  use_metacells = TRUE, assay = "RNA", layer = "data"
)
datExpr <- GetDatExpr(alldata)
saveRDS(datExpr, file.path(EXPR_DIR, "network_datExpr_metacells_by_genes.rds"))
write.csv(data.frame(gene = rownames(alldata[["RNA"]]),
                    selected_by_fraction = rownames(alldata[["RNA"]]) %in% selected_genes,
                    used_in_network = rownames(alldata[["RNA"]]) %in% colnames(datExpr)),
          file.path(TABLE_DIR, "all_genes_network_status.csv"), row.names = FALSE)
write.csv(data.frame(gene = colnames(datExpr)),
          file.path(TABLE_DIR, "network_gene_background.csv"), row.names = FALSE)

# Step 19.7：评估软阈值，先保存图和建网前检查点
# bicor是稳健相关；评估与建网使用相同的相关方法和signed网络。

alldata <- TestSoftPowers(alldata, networkType = "signed", corFnc = "bicor")
power_table <- GetPowerTable(alldata)
write.csv(power_table, file.path(TABLE_DIR, "soft_power_table.csv"), row.names = FALSE)
ggsave(file.path(PLOT_DIR, "soft_power.pdf"), wrap_plots(PlotSoftPowers(alldata), ncol = 2),
       width = 12, height = 9)
saveRDS(alldata, file.path(OUT_DIR, "eight_organs_before_network.rds"))

# 默认取Power>=3、R²>=0.8、斜率为负的最小Power，作为本次启发式选择。
# 没有满足条件的值时，停止并提示查看图；不强行套用作者的Power。
if (is.null(SOFT_POWER)) {
  eligible <- with(power_table,
    is.finite(SFT.R.sq) & is.finite(slope) & Power >= 3 & SFT.R.sq >= 0.8 & slope < 0
  )
  if (!any(eligible)) stop("没有符合规则的软阈值。请查看soft_power.pdf，手动选择SOFT_POWER后继续Step19.8。")
  SOFT_POWER <- min(power_table$Power[eligible])
}
cat("\n本次SOFT_POWER =", SOFT_POWER, "\n")

# Step 19.8：构建网络、识别模块
# 如需重跑，从建网前检查点读取，填写SOFT_POWER后从这里继续。
# alldata <- readRDS(file.path(OUT_DIR, "eight_organs_before_network.rds"))
# SOFT_POWER <- 你根据图选择的数值
# setwd(OUT_DIR)
# author_reference <- alldata[[]][, c("author_cell_id", "cell_type"), drop = FALSE]
alldata <- ConstructNetwork(
  alldata, soft_power = SOFT_POWER, networkType = "signed", corType = "bicor",
  minModuleSize = 50, tom_outdir = "TOM",
  tom_name = paste0(WGCNA_NAME, "_power", SOFT_POWER), overwrite_tom = TRUE, randomSeed = 1
)
saveRDS(alldata, file.path(OUT_DIR, "eight_organs_after_network.rds"))
pdf(file.path(PLOT_DIR, "module_dendrogram.pdf"), width = 12, height = 7)
PlotDendrogram(alldata, main = "8 organs | hdWGCNA modules")
dev.off()

# Step 19.9：按照作者逻辑计算MEs和Harmony校正后的hMEs
# 作者先从orig.ident提取器官前缀作为group；这里从sample去掉_Rep1/_Rep2得到同样含义。
# 例如Culm_Rep1和Culm_Rep2都变成Culm。
#
# 不使用identical()直接比较两个Seurat metadata列：
# identical()还会比较向量的类型和属性，即使每个文本值都相同，
# 只要其中一列是factor或带有不同属性，也可能返回FALSE。
group_from_sample <- sub(
  "_Rep[0-9]+$",
  "",
  trimws(as.character(alldata$sample))
)

tissue_value <- trimws(
  as.character(alldata$tissue)
)

# 逐个细胞比较真正的文本内容。
mismatch <- is.na(group_from_sample) |
  is.na(tissue_value) |
  group_from_sample != tissue_value

if (any(mismatch)) {
  mismatch_table <- unique(data.frame(
    sample = as.character(alldata$sample[mismatch]),
    group_from_sample = group_from_sample[mismatch],
    tissue = tissue_value[mismatch],
    stringsAsFactors = FALSE
  ))

  cat("\nsample推导结果与tissue不一致的记录：\n")
  print(mismatch_table, row.names = FALSE)

  stop("从sample得到的group与tissue确实存在值不一致，请查看上表")
}

# 检查通过后再写入metadata。
alldata$group <- group_from_sample
print(table(group = alldata$group, tissue = alldata$tissue))

# ModuleEigengenes在每个模块内部对基因表达做ScaleData和PCA：
# MEs  = 未校正的模块第一主成分；hMEs = 按group进行Harmony校正后的模块特征值。
# 注意：这里的group等同于tissue，是为了复现作者做法；校正可能削弱部分器官差异，
# 因此本脚本同时保存MEs和hMEs，便于后续比较。
alldata <- ModuleEigengenes(
  alldata,
  assay = "RNA",
  group.by.vars = "group",
  verbose = FALSE
)

# 先确认Harmony确实生成了hMEs。新版GetMEs在hMEs缺失时可能返回MEs，
# 所以必须直接检查当前hdWGCNA实验内部的hMEs，不能只判断GetMEs结果是否为NULL。
if (is.null(alldata@misc[[WGCNA_NAME]]$hMEs)) {
  stop("没有生成hMEs，请检查Harmony安装、group列和ModuleEigengenes运行结果")
}

# 提取两套模块特征值；行是细胞，列是模块。
MEs <- GetMEs(alldata, harmonized = FALSE)
hMEs <- GetMEs(alldata, harmonized = TRUE)
stopifnot(
  identical(rownames(MEs), rownames(hMEs)),
  identical(rownames(MEs), colnames(alldata)),
  setequal(colnames(MEs), colnames(hMEs))
)

# Step 19.10：分别使用MEs和hMEs计算两套kME
# 两个分支都从同一个建网结果开始，因而网络、TOM和初始模块完全相同。
# group.by指定metadata中的分组列；group_name指定实际纳入计算的八个器官。
# sparse=FALSE和reassign_modules=TRUE沿用作者做法。
# reassign_modules=TRUE表示：若基因在原模块中的kME为负，可重新分配到kME最高的模块。
network_base <- alldata

# ---------- 19.10A：未经Harmony校正的MEs-kME ----------
alldata_MEs <- ModuleConnectivity(
  network_base,
  group.by = "tissue",
  group_name = organs,
  assay = "RNA",
  layer = "data",
  harmonized = FALSE,
  corFnc = "bicor",
  corOptions = "use='p'",
  sparse = FALSE,
  reassign_modules = TRUE
)
alldata_MEs <- ResetModuleNames(alldata_MEs, new_name = MODULE_PREFIX)

modules_MEs <- GetModules(alldata_MEs)
real_modules_MEs <- setdiff(unique(as.character(modules_MEs$module)), "grey")
hub_genes_MEs <- data.frame(gene_name = character(), module = character(), kME = numeric())
if (length(real_modules_MEs) > 0) {
  hub_genes_MEs <- GetHubGenes(alldata_MEs, n_hubs = 10, mods = real_modules_MEs)
}

write.csv(modules_MEs, file.path(TABLE_DIR, "module_genes_and_kME_MEs.csv"), row.names = FALSE)
write.csv(hub_genes_MEs, file.path(TABLE_DIR, "top10_hub_genes_MEs.csv"), row.names = FALSE)
#### 模块两两相关性
###ModuleCorrelogram(seob)
if (length(real_modules_MEs) > 0) {
  ggsave(
    file.path(PLOT_DIR, "module_kME_and_hubs_MEs.pdf"),
    PlotKMEs(alldata_MEs, n_hubs = 10, ncol = 5),
    width = 18, height = 4 * ceiling(length(real_modules_MEs) / 5), limitsize = FALSE
  )

  module_plots_MEs <- ModuleFeaturePlot(
    alldata_MEs,
    module_names = real_modules_MEs,
    features = "MEs",
    reduction = "umap",
    order_points = TRUE,
    raster = TRUE
  )
  ggsave(
    file.path(PLOT_DIR, "module_activity_UMAP_MEs.pdf"),
    wrap_plots(module_plots_MEs, ncol = 3),
    width = 15, height = 4 * ceiling(length(real_modules_MEs) / 3), limitsize = FALSE
  )
}

# ---------- 19.10B：Harmony校正后的hMEs-kME（作者式主结果） ----------
alldata <- ModuleConnectivity(
  network_base,
  group.by = "tissue",
  group_name = organs,
  assay = "RNA",
  layer = "data",
  harmonized = TRUE,
  corFnc = "bicor",
  corOptions = "use='p'",
  sparse = FALSE,
  reassign_modules = TRUE
)

# Step 19.11：整理hMEs主结果并统一模块名称
# ResetModuleNames只改变名称，不重新建网。
# 作者原代码在重命名前调用PlotKMEs；这里先重命名再导出结果，
# 让图、结果表和后续富集分析统一使用alldata-M1、alldata-M2……
alldata <- ResetModuleNames(alldata, new_name = MODULE_PREFIX)

modules_hMEs <- GetModules(alldata)
MEs <- GetMEs(alldata, harmonized = FALSE)
hMEs <- GetMEs(alldata, harmonized = TRUE)
real_modules_hMEs <- setdiff(unique(as.character(modules_hMEs$module)), "grey")

hub_genes_hMEs <- data.frame(gene_name = character(), module = character(), kME = numeric())
if (length(real_modules_hMEs) > 0) {
  hub_genes_hMEs <- GetHubGenes(alldata, n_hubs = 10, mods = real_modules_hMEs)
}

write.csv(modules_hMEs, file.path(TABLE_DIR, "module_genes_and_kME_hMEs.csv"), row.names = FALSE)
write.csv(hub_genes_hMEs, file.path(TABLE_DIR, "top10_hub_genes_hMEs.csv"), row.names = FALSE)

# 将两套kME结果一起保存为独立RDS，并写入最终Seurat对象。
# 最终对象的标准modules表是hMEs分支；MEs分支保存在dual_kME_results中。
dual_kME_results <- list(
  MEs = list(modules = modules_MEs, hub_genes = hub_genes_MEs),
  hMEs = list(modules = modules_hMEs, hub_genes = hub_genes_hMEs)
)
saveRDS(dual_kME_results, file.path(TABLE_DIR, "dual_kME_results_MEs_and_hMEs.rds"))
alldata@misc[[WGCNA_NAME]]$dual_kME_results <- dual_kME_results

# 作者没有运行ModuleExprScore；因此这里不添加Seurat/UCell模块分数。
# MEs和hMEs均保存，行是细胞、列是重命名后的模块。
saveRDS(MEs, file.path(EXPR_DIR, "module_eigengenes_MEs_cells_by_modules.rds"))
saveRDS(hMEs, file.path(EXPR_DIR, "module_eigengenes_hMEs_cells_by_modules.rds"))
write.csv(data.frame(cell_id = rownames(MEs), MEs, check.names = FALSE),
          file.path(EXPR_DIR, "module_eigengenes_MEs_cells_by_modules.csv"), row.names = FALSE)
write.csv(data.frame(cell_id = rownames(hMEs), hMEs, check.names = FALSE),
          file.path(EXPR_DIR, "module_eigengenes_hMEs_cells_by_modules.csv"), row.names = FALSE)

# 分别计算每个器官的平均MEs与平均hMEs，方便检查Harmony校正前后的变化。
cell_tissue <- alldata$tissue[match(rownames(MEs), colnames(alldata))]
ME_by_tissue <- aggregate(MEs, by = list(tissue = cell_tissue), FUN = mean)
hME_by_tissue <- aggregate(hMEs, by = list(tissue = cell_tissue), FUN = mean)
write.csv(ME_by_tissue, file.path(TABLE_DIR, "mean_MEs_by_tissue.csv"), row.names = FALSE)
write.csv(hME_by_tissue, file.path(TABLE_DIR, "mean_hMEs_by_tissue.csv"), row.names = FALSE)

# Step 19.12：保存最终对象、参数和作者式模块展示图
stopifnot(identical(alldata[[]][, c("author_cell_id", "cell_type"), drop = FALSE], author_reference))
saveRDS(alldata, file.path(OUT_DIR, "eight_organs_hdwgcna.rds"))
saveRDS(list(input = INPUT, organs = organs, wgcna_name = WGCNA_NAME,
             counts_source = "Cell Ranger ARC raw", annotation_source = "Author cluster_names",
             pca_nfeatures = NFEATURES, dims = DIMS, fraction = FRACTION,
             gene_selection_group = "tissue", k = K, min_cells = MIN_CELLS,
             max_shared = MAX_SHARED, metacell_mode = "average", soft_power = SOFT_POWER,
             networkType = "signed", network_cor = "bicor", minModuleSize = 50,
             harmony = TRUE, harmony_group = "group", group_source = "tissue derived from sample",
             kME = c("bicor with MEs", "bicor with hMEs"),
             default_kME_in_final_object = "hMEs", kME_sparse = FALSE,
             reassign_modules = TRUE,
             module_prefix = MODULE_PREFIX, seed = 1, threads = THREADS),
        file.path(TABLE_DIR, "analysis_parameters.rds"))
capture.output(sessionInfo(), file = file.path(OUT_DIR, "sessionInfo.txt"))

if (length(real_modules_hMEs) > 0) {
  # 展示hMEs分支中每个模块kME最高的基因；ncol=5沿用作者布局。
  ggsave(
    file.path(PLOT_DIR, "module_kME_and_hubs_hMEs.pdf"),
    PlotKMEs(alldata, n_hubs = 10, ncol = 5),
    width = 18, height = 4 * ceiling(length(real_modules_hMEs) / 5), limitsize = FALSE
  )

  # 在共同RNA UMAP上展示Harmony校正后的模块特征值hMEs。
  module_plots <- ModuleFeaturePlot(
    alldata,
    module_names = real_modules_hMEs,
    features = "hMEs",
    reduction = "umap",
    order_points = TRUE,
    raster = TRUE
  )
  ggsave(file.path(PLOT_DIR, "module_activity_UMAP_hMEs.pdf"), wrap_plots(module_plots, ncol = 3),
         width = 15, height = 4 * ceiling(length(real_modules_hMEs) / 3), limitsize = FALSE)
}
rm(network_base, alldata_MEs)
gc()
cat("\nMEs分支模块：\n")
print(table(modules_MEs$module))
cat("\nhMEs分支模块：\n")
print(table(modules_hMEs$module))
cat("\n全部结果保存在：", OUT_DIR, "\n")
###seob <- ModuleExprScore(          # 用 top 25 hub 基因打模块分
 # seob,
 # n_genes = 25,
 # method = "Seurat"   # 或 "UCell"
#)
