# ============================================================
# Step 14：CellBender版，同组织/时期合并两个重复，建立 SCT 聚类空间
# 输入：CellBender版Step13 的22个 Singlet 对象（去背景 RNA counts）
# 输出：11个候选聚类对象组成的 group_list，以及 UMAP、clustree
# ============================================================

rm(list = ls())
library(Seurat)
library(ggplot2)
library(patchwork)
library(clustree)
library(future)

options(Seurat.object.assay.version = "v5")
plan(sequential)
set.seed(1)

# Step 14.1：读取数据，设置路径和参数
ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"
INPUT <- file.path(
  ROOT, "results/analysis_2026/step13_QC_DoubletFinder_cellbender/all_samples_QC_DoubletFinder.rds"
)
OUT_DIR <- file.path(ROOT, "results/analysis_2026/step14_merge_replicates_cellbender")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
seob_list <- readRDS(INPUT)

groups <- c(
  "Culm", "Flag_Leaf", "Leaf", "Root", "SAM", "Tiller_Bud",
  "SP", "Spikelet", "Spikelet_s3", "Spikelet_s4", "Spikelet_s6"
)

NFEATURES <- 3000L                        # SCT 高变基因数量
N_PCS <- 50L                             # 计算50个主成分
DIMS <- 1:30                             # 使用前30个主成分
RESOLUTIONS <- seq(0.1, 0.5, by = 0.05)  # 保存这些候选聚类
PLOT_RESOLUTIONS <- c(0.1, 0.2, 0.3)     # UMAP展示其中三套聚类

group_list <- list()

# 每次处理一个组织/时期，例如 Culm_Rep1 + Culm_Rep2。
for (group in groups) {
  cat("\n========== Step 14 |", group, "==========\n")
  group_dir <- file.path(OUT_DIR, group)
  dir.create(group_dir, recursive = TRUE, showWarnings = FALSE)

  # Step 14.2：提取两个重复，合并对象和 RNA counts layers
  ids <- paste0(group, c("_Rep1", "_Rep2"))
  if (!all(ids %in% names(seob_list))) stop(group, " 缺少 Rep1 或 Rep2 对象")

  obj <- merge(
    x = seob_list[[ids[1]]],
    y = seob_list[[ids[2]]],
    add.cell.ids = ids,
    merge.data = FALSE
  )
  DefaultAssay(obj) <- "RNA"
  obj <- JoinLayers(obj, assay = "RNA", layers = "counts", new = "counts")
  obj$analysis_group <- group

  # Step 14.3：从合并后的CellBender RNA counts建立新的SCT assay和PCA
  # 此路线不再叠加 NormalizeData、FindVariableFeatures、ScaleData。
  obj <- SCTransform(
    obj, assay = "RNA", vst.flavor = "v2",
    variable.features.n = NFEATURES,
    conserve.memory = FALSE, seed.use = 1, verbose = FALSE
  )
  obj <- RunPCA(
    obj, assay = "SCT", npcs = N_PCS, seed.use = 1, verbose = FALSE
  )

  # Step 14.4：使用 PCA 建邻居图、UMAP和多套候选聚类
  obj <- FindNeighbors(obj, reduction = "pca", dims = DIMS, verbose = FALSE)
  obj <- RunUMAP(
    obj, reduction = "pca", dims = DIMS,
    umap.method = "uwot", metric = "cosine", seed.use = 1, verbose = FALSE
  )
  obj <- FindClusters(
    obj, graph.name = "SCT_snn", resolution = RESOLUTIONS,
    random.seed = 1, verbose = FALSE
  )

  # Step 14.5：画候选聚类、重复分布和 clustree
  # 各套候选编号保存在 SCT_snn_res.0.1 等 metadata 列中。
  p_clusters <- DimPlot(
    obj, reduction = "umap",
    group.by = paste0("SCT_snn_res.", PLOT_RESOLUTIONS),
    label = TRUE, repel = TRUE, ncol = 3
  ) + plot_annotation(title = group)

  p_replicates <- DimPlot(
    obj, reduction = "umap", group.by = "sample"
  ) + ggtitle(paste(group, "| Rep1 / Rep2"))

  p_tree <- clustree(obj[[]], prefix = "SCT_snn_res.") + ggtitle(group)

  ggsave(file.path(group_dir, "UMAP_resolutions.pdf"), p_clusters,
         width = 15, height = 5)
  ggsave(file.path(group_dir, "UMAP_replicates.pdf"), p_replicates,
         width = 8, height = 6)
  ggsave(file.path(group_dir, "clustree.pdf"), p_tree,
         width = 10, height = 12)

  # Step 14.6：保存单组织对象，再放入 group_list
  obj@misc$step14_parameters <- list(
    counts_source = "CellBender", input_file = INPUT,
    normalization = "SCTransform v2", nfeatures = NFEATURES,
    npcs = N_PCS, dims = DIMS, resolutions = RESOLUTIONS
  )
  saveRDS(obj, file.path(group_dir, paste0(group, "_resolution_candidates.rds")))
  group_list[[group]] <- obj
  rm(obj, p_clusters, p_replicates, p_tree)
  gc()
}

# Step 14.7：保存总列表，第15步从这里提取单个组织进行注释
saveRDS(group_list, file.path(OUT_DIR, "all_tissues_resolution_candidates.rds"))
capture.output(sessionInfo(), file = file.path(OUT_DIR, "sessionInfo.txt"))
cat("\nFinished:", OUT_DIR, "\n")
