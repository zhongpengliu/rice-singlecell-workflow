# ============================================================
# Step 19：8 器官的全局 RNA 共表达网络（Seurat v5 + 新版 hdWGCNA）
# 输入：Step 15 的 annotated_list.rds
# 流程：合并8器官 → PCA → metacells → 网络 → MEs和hMEs → 核心基因
# ============================================================

library(Seurat)
library(WGCNA)
library(hdWGCNA)
library(harmony)
library(ggplot2)
library(patchwork)

ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"
OUT_DIR <- file.path(ROOT, "results/step19_hdwgcna_8_organs")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
setwd(OUT_DIR)       # 网络文件和缓存统一写在结果目录

THREADS <- 64L       # WGCNA 多线程计算；需申请对应的 CPU 数
NFEATURES <- 2000L   # 用于 PCA 的高变基因数，不是建网基因数
DIMS <- 1:30         # metacells 使用的 PCA 维度
K <- 25L            # 每个 metacell 聚合约25个相近细胞
SOFT_POWER <- 9      # 论文为9、公开代码为8；结合 soft_power.pdf 判断

enableWGCNAThreads(nThreads = THREADS)
future::plan("sequential")  # Seurat顺序运行，WGCNA使用上面的多线程
set.seed(1)

# ============================================================
# Step 19.1：提取并合并8个器官
# SP = Panicle SP8；Spikelet = Seed，沿用你之前确认的名称映射。
# ============================================================

annotated_list <- readRDS(file.path(
  ROOT, "results/step15_manual_annotation/annotated_list.rds"
))

organs <- c(
  "Root", "Culm", "Leaf", "Flag_Leaf",
  "SAM", "Tiller_Bud", "SP", "Spikelet"
)

if (!all(organs %in% names(annotated_list))) {
  stop("annotated_list 缺少器官，请检查 names(annotated_list)")
}

organ_list <- annotated_list[organs]

# 这个小循环只添加器官标签；sample 和 cell_type 继续保留。
for (organ in organs) {
  organ_list[[organ]]$tissue <- organ
}

alldata <- merge(
  x = organ_list[[1]], y = organ_list[-1],
  add.cell.ids = organs, merge.data = FALSE, merge.dr = FALSE
)

DefaultAssay(alldata) <- "RNA"
alldata <- JoinLayers(alldata, assay = "RNA")
print(table(alldata$tissue, alldata$sample))

# ============================================================
# Step 19.2：共同RNA空间
# PCA用于寻找近邻；UMAP用于展示。沿用已有cell_type，不重新聚类。
# ============================================================

alldata <- NormalizeData(alldata, assay = "RNA", verbose = FALSE)
alldata <- FindVariableFeatures(alldata, nfeatures = NFEATURES, verbose = FALSE)
alldata <- ScaleData(alldata, verbose = FALSE)
alldata <- RunPCA(alldata, npcs = 30, seed.use = 1, verbose = FALSE)
alldata <- RunUMAP(
  alldata, reduction = "pca", dims = DIMS,
  umap.method = "uwot", metric = "cosine", seed.use = 1, verbose = FALSE
)

ggsave(
  file.path(OUT_DIR, "eight_organs_UMAP.pdf"),
  plot = DimPlot(alldata, reduction = "umap", group.by = "tissue"),
  width = 10, height = 7
)

# ============================================================
# Step 19.3：筛选建网基因、构建并标准化metacells
# 5%：基因至少在全部细胞的5%中表达。
# tissue + sample：仅在同器官、同重复内聚合，避免混合Rep1/Rep2。
# 作者只按tissue聚合、max_shared=100；本版改为sample分开、最多共享10细胞。
# ============================================================

alldata <- SetupForWGCNA(
  alldata, gene_select = "fraction", fraction = 0.05,
  assay = "RNA", wgcna_name = "eight_organs"
)

alldata <- MetacellsByGroups(
  alldata,
  group.by = c("tissue", "sample"), ident.group = "tissue",
  reduction = "pca", dims = DIMS,
  assay = "RNA", layer = "counts",
  k = K, min_cells = 100, max_shared = 10
)

alldata <- NormalizeMetacells(alldata)
metacells <- GetMetacellObject(alldata)
print(table(metacells$tissue, metacells$sample))

if (!all(unique(alldata$sample) %in% unique(metacells$sample))) {
  stop("有原始样本未生成metacells，请检查是否至少有100个细胞")
}

# ============================================================
# Step 19.4：表达矩阵和soft power评估
# 全部器官的metacells一起建网；评估和建网统一使用bicor稳健相关。
# ============================================================

alldata <- SetDatExpr(
  alldata, group.by = "tissue", group_name = organs,
  use_metacells = TRUE, assay = "RNA", layer = "data"
)

alldata <- TestSoftPowers(alldata, networkType = "signed", corFnc = "bicor")

ggsave(
  file.path(OUT_DIR, "soft_power.pdf"),
  plot = wrap_plots(PlotSoftPowers(alldata), ncol = 2),
  width = 12, height = 9
)
write.csv(GetPowerTable(alldata), file.path(OUT_DIR, "soft_power_table.csv"), row.names = FALSE)
saveRDS(alldata, file.path(OUT_DIR, "eight_organs_before_network.rds"))

# ============================================================
# Step 19.5：构建全局网络，识别模块
# 模块数量由数据决定，不强制得到9个模块。
# 看soft-power图后，若要更改参数，可读取下面的检查点，从本步重跑：
# alldata <- readRDS(file.path(OUT_DIR, "eight_organs_before_network.rds"))
# SOFT_POWER <- 你选择的数值
# ============================================================

alldata <- ConstructNetwork(
  alldata, soft_power = SOFT_POWER,
  networkType = "signed", corType = "bicor", minModuleSize = 50,
  tom_outdir = "TOM",
  tom_name = paste0("eight_organs_power", SOFT_POWER),
  overwrite_tom = TRUE, randomSeed = 1
)

pdf(file.path(OUT_DIR, "module_dendrogram.pdf"), width = 12, height = 7)
PlotDendrogram(alldata, main = "8 organs | hdWGCNA modules")
dev.off()
saveRDS(alldata, file.path(OUT_DIR, "eight_organs_after_network.rds"))

# ============================================================
# Step 19.6.1：同时计算未校正MEs和Harmony校正后的hMEs
# ME是模块表达的第一主成分；kME用Pearson相关寻找核心基因。
# 作者group来自orig.ident的下划线前缀，可能对应器官；本版明确使用tissue。
# 这是对作者分组的推断，不是已核实的原始对象取值。
# hMEs用于对照作者的展示；MEs用于观察未经Harmony校正的器官差异。
# 若只重跑本步及后续，可先读取建网后的检查点，无需重新建网：
# alldata <- readRDS(file.path(OUT_DIR, "eight_organs_after_network.rds"))
# ============================================================

alldata$group <- alldata$tissue
print(table(alldata$group, alldata$sample))

alldata <- ScaleData(alldata, features = VariableFeatures(alldata), verbose = FALSE)
alldata <- ModuleEigengenes(alldata, assay = "RNA", group.by.vars = "group")
if (is.null(alldata@misc[["eight_organs"]]$hMEs)) {
  stop("未生成hMEs，请检查ModuleEigengenes和Harmony的运行结果")
}

# ============================================================
# Step 19.6.2：分别计算两套kME和核心基因
# reassign_modules=FALSE：固定建网得到的模块归属，让两套结果可直接对照。
# 先保存hMEs结果，再计算MEs结果；最终对象默认保留MEs对应的kME。
# ============================================================

alldata <- ModuleConnectivity(
  alldata, group.by = "tissue", group_name = organs,
  assay = "RNA", layer = "data", harmonized = TRUE,
  corFnc = "cor", corOptions = "use='p'", sparse = FALSE,
  reassign_modules = FALSE
)
# 先计算kME，再统一模块编号；两套ME矩阵也会同步改名。
alldata <- ResetModuleNames(alldata, new_name = "M")
MEs <- GetMEs(alldata, harmonized = FALSE)
hMEs <- GetMEs(alldata, harmonized = TRUE)
# 比较两套结果时按模块名称对应，列顺序可能不同。
modules_hMEs <- GetModules(alldata)
hub_genes_hMEs <- GetHubGenes(alldata, n_hubs = 10)
n_modules <- length(setdiff(unique(as.character(modules_hMEs$module)), "grey"))

ggsave(
  file.path(OUT_DIR, "module_kME_and_hub_genes_hMEs.pdf"),
  plot = PlotKMEs(alldata, ncol = 3),
  width = 15, height = 4 * ceiling(n_modules / 3), limitsize = FALSE
)

alldata <- ModuleConnectivity(
  alldata, group.by = "tissue", group_name = organs,
  assay = "RNA", layer = "data", harmonized = FALSE,
  corFnc = "cor", corOptions = "use='p'", sparse = FALSE,
  reassign_modules = FALSE
)
modules <- GetModules(alldata)
hub_genes <- GetHubGenes(alldata, n_hubs = 10)

# 两套kME另存到最终对象，避免后一次计算覆盖前一次结果。
alldata@misc$kME_comparison <- list(
  MEs = modules,
  hMEs = modules_hMEs
)

# ============================================================
# Step 19.7：保存结果与绘图
# M1、M2只是本次编号；grey是未分配模块的基因。Low_细胞标签继续保留。
# 原有文件名继续保存MEs结果；带hMEs后缀的文件保存校正后的结果。
# ============================================================

print(table(modules$module))

write.csv(modules, file.path(OUT_DIR, "module_genes_and_kME.csv"), row.names = FALSE)
write.csv(hub_genes, file.path(OUT_DIR, "top10_hub_genes.csv"), row.names = FALSE)
write.csv(modules_hMEs, file.path(OUT_DIR, "module_genes_and_kME_hMEs.csv"), row.names = FALSE)
write.csv(hub_genes_hMEs, file.path(OUT_DIR, "top10_hub_genes_hMEs.csv"), row.names = FALSE)
saveRDS(MEs, file.path(OUT_DIR, "module_eigengenes.rds"))
saveRDS(hMEs, file.path(OUT_DIR, "module_harmonized_eigengenes.rds"))
saveRDS(alldata, file.path(OUT_DIR, "eight_organs_hdwgcna.rds"))

ggsave(
  file.path(OUT_DIR, "module_kME_and_hub_genes.pdf"),
  plot = PlotKMEs(alldata, ncol = 3),
  width = 15, height = 4 * ceiling(n_modules / 3), limitsize = FALSE
)

module_plots <- ModuleFeaturePlot(alldata, features = "MEs", reduction = "umap", raster = TRUE)
ggsave(
  file.path(OUT_DIR, "module_activity_UMAP.pdf"),
  plot = wrap_plots(module_plots, ncol = 3),
  width = 15, height = 4 * ceiling(n_modules / 3), limitsize = FALSE
)

module_plots_hMEs <- ModuleFeaturePlot(alldata, features = "hMEs", reduction = "umap", raster = TRUE)
ggsave(
  file.path(OUT_DIR, "module_activity_UMAP_hMEs.pdf"),
  plot = wrap_plots(module_plots_hMEs, ncol = 3),
  width = 15, height = 4 * ceiling(n_modules / 3), limitsize = FALSE
)

writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
cat("\nFinished: ", OUT_DIR, "\n", sep = "")
