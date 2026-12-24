# ============================================================
# Step 14：合并同器官的两个重复，重新降维，保留作者注释
# 输入：Step13 ARC raw版的16个已注释样本对象
# 输出：8个器官的group_list、UMAP、clustree和作者marker图
# RNA counts来自自己的ARC raw；cell_type来自作者cluster_names。
###核心含义：第14步将同一器官的Rep1、Rep2合并，保留作者注释，重新标准化、降维和聚类，并绘图检查细胞类型与重复样本的分布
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

# Step 14.1：读取已注释样本，设置路径和参数
ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"
INPUT <- file.path(
  ROOT, "results/analysis_2026/step13_author_cells_arc_raw/annotated_list.rds"
)
OUT_DIR <- file.path(
  ROOT, "results/analysis_2026/step14_merge_replicates_author_arc_raw"
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
sample_list <- readRDS(INPUT)

groups <- c("Culm", "Flag_Leaf", "Leaf", "Root", "SAM", "Tiller_Bud", "SP", "Spikelet")
NFEATURES <- 3000L                      # SCT高变基因数量
N_PCS <- 50L                            # 计算50个主成分
DIMS <- 1:30                            # 使用前30个主成分
RESOLUTIONS <- seq(0.1, 0.5, by = 0.05) # 候选聚类，不改变作者cell_type
PLOT_RESOLUTIONS <- c(0.1, 0.2, 0.3)    # UMAP展示其中三套聚类

# marker文件存在时，额外绘制RNA表达DotPlot；没有时可先完成降维。
MARKER_FILE <- file.path(ROOT, "results/step15_author_markers/author_markers.rds")
author_markers <- if (file.exists(MARKER_FILE)) readRDS(MARKER_FILE) else NULL
if (is.null(author_markers)) message("未找到作者marker文件，本次跳过DotPlot。")

group_list <- list()
cell_counts <- list()

for (group in groups) {
  cat("\n========== Step 14 |", group, "==========\n")
  group_dir <- file.path(OUT_DIR, group)
  dir.create(group_dir, recursive = TRUE, showWarnings = FALSE)

  # Step 14.2：取出Rep1、Rep2，合并RNA counts
  ids <- paste0(group, c("_Rep1", "_Rep2"))
  if (!all(ids %in% names(sample_list))) stop(group, " 缺少Rep1或Rep2对象")
  # Step13已经添加样本前缀，此处不再次添加前缀。
  if (anyDuplicated(c(colnames(sample_list[[ids[1]]]), colnames(sample_list[[ids[2]]])))) {
    stop(group, " 两个重复的细胞名存在重复，请检查Step13样本前缀")
  }
  obj <- merge(x = sample_list[[ids[1]]], y = sample_list[[ids[2]]], merge.data = FALSE)
  DefaultAssay(obj) <- "RNA"
  obj <- JoinLayers(obj, assay = "RNA", layers = "counts", new = "counts")
  obj$analysis_group <- group
  obj$tissue <- group

  required <- c("sample", "cell_type", "author_cell_id", "nCount_RNA")
  if (!all(required %in% colnames(obj[[]]))) stop(group, " 缺少Step13作者注释字段")
  if (anyNA(obj$cell_type) || anyNA(obj$nCount_RNA) ||
      !setequal(unique(as.character(obj$sample)), ids)) {
    stop(group, " 作者注释、RNA计数或重复样本信息不完整")
  }

  # Step 14.3：仅排除RNA总计数为0的细胞，避免SCT的log(UMI)出现无穷值
  # 不追加基因数、UMI下限、MAD或DoubletFinder过滤；Step13完整列表不修改。
  input_by_sample <- table(factor(obj$sample, levels = ids))
  zero_cells <- colnames(obj)[obj$nCount_RNA == 0]
  zero_by_sample <- table(factor(obj$sample[obj$nCount_RNA == 0], levels = ids))
  write.csv(
    data.frame(cell_id = zero_cells, obj[[]][zero_cells, , drop = FALSE],
               row.names = NULL, check.names = FALSE),
    file.path(group_dir, "zero_RNA_cells_excluded.csv"), row.names = FALSE
  )
  if (length(zero_cells) > 0) {
    message(group, " 排除RNA零计数细胞：", length(zero_cells))
    if (length(zero_cells) == ncol(obj)) stop(group, " 所有细胞RNA计数均为0")
    obj <- subset(obj, cells = setdiff(colnames(obj), zero_cells))
  }
  if (!setequal(unique(as.character(obj$sample)), ids)) stop(group, " 排除零计数后缺少一个重复")
  cell_counts[[group]] <- data.frame(
    analysis_group = group, sample = ids,
    Step13_cells = as.numeric(input_by_sample),
    zero_RNA_excluded = as.numeric(zero_by_sample),
    Step14_cells = as.numeric(table(factor(obj$sample, levels = ids)))
  )
  print(cell_counts[[group]], row.names = FALSE)
  author_reference <- obj[[]][, c("author_cell_id", "cell_type"), drop = FALSE]

  # Step 14.4：合并后重新生成RNA data，再建立SCT、PCA
  # RNA data用于marker表达展示；SCT用于降维和聚类。
  obj <- NormalizeData(obj, assay = "RNA", verbose = FALSE)
  obj <- SCTransform(
    obj, assay = "RNA", vst.flavor = "v2", variable.features.n = NFEATURES,
    conserve.memory = FALSE, seed.use = 1, verbose = FALSE
  )
  obj <- RunPCA(obj, assay = "SCT", npcs = N_PCS, seed.use = 1, verbose = FALSE)

  # Step 14.5：用PCA建立邻居图、UMAP和候选聚类
  obj <- FindNeighbors(obj, reduction = "pca", dims = DIMS, verbose = FALSE)
  obj <- RunUMAP(
    obj, reduction = "pca", dims = DIMS, umap.method = "uwot",
    metric = "cosine", seed.use = 1, verbose = FALSE
  )
  obj <- FindClusters(
    obj, graph.name = "SCT_snn", resolution = RESOLUTIONS,
    random.seed = 1, verbose = FALSE
  )
  # 新聚类编号写入seurat_clusters和SCT_snn_res.*；作者cell_type保持不变。
  stopifnot(identical(obj[[]][, c("author_cell_id", "cell_type"), drop = FALSE], author_reference))
  Idents(obj) <- "cell_type"

  # Step 14.6：展示作者注释、重复分布、候选聚类和clustree
  p_author <- DimPlot(obj, group.by = "cell_type", label = TRUE, repel = TRUE) +
    ggtitle(paste(group, "| Author cell types"))
  p_replicates <- DimPlot(obj, group.by = "sample") +
    ggtitle(paste(group, "| Rep1 / Rep2"))
  p_clusters <- DimPlot(
    obj, group.by = paste0("SCT_snn_res.", PLOT_RESOLUTIONS),
    label = TRUE, repel = TRUE, ncol = 3
  ) + plot_annotation(title = group)
  p_tree <- clustree(obj[[]], prefix = "SCT_snn_res.") + ggtitle(group)

  ggsave(file.path(group_dir, "UMAP_author_annotations.pdf"), p_author, width = 11, height = 7)
  ggsave(file.path(group_dir, "UMAP_replicates.pdf"), p_replicates, width = 8, height = 6)
  ggsave(file.path(group_dir, "UMAP_resolutions.pdf"), p_clusters, width = 15, height = 5)
  ggsave(file.path(group_dir, "clustree.pdf"), p_tree, width = 10, height = 12)

  # 作者注释和两个重复放在同一页，方便检查。
  p_overview <- p_author | p_replicates
  ggsave(file.path(group_dir, "UMAP_annotation_and_replicates.pdf"), p_overview,
         width = 19, height = 7)

  # 按作者细胞类型检查marker；使用RNA，避免稀有基因在SCT中缺失。
  if (!is.null(author_markers)) {
    markers <- author_markers$markers_by_group[[group]]
    if (is.null(markers)) stop(group, " marker文件缺少该器官，请检查Step15.1")
    all_markers <- unique(unlist(markers, use.names = FALSE))
    missing_markers <- setdiff(all_markers, rownames(obj[["RNA"]]))
    write.csv(data.frame(gene = missing_markers),
              file.path(group_dir, "missing_RNA_markers.csv"), row.names = FALSE)
    marker_list <- intersect(all_markers, rownames(obj[["RNA"]]))
    if (length(marker_list) > 0) {
      p_marker <- DotPlot(obj, assay = "RNA", features = marker_list, group.by = "cell_type") +
        theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
        ggtitle(paste(group, "| Author markers in RNA"))
      ggsave(file.path(group_dir, "DotPlot_author_markers.pdf"), p_marker, width = 14, height = 8)
      write.csv(p_marker$data, file.path(group_dir, "author_marker_expression.csv"), row.names = FALSE)
      rm(p_marker)
    } else {
      message(group, " RNA中没有可绘制的作者marker。")
    }
  }

  # Step 14.7：保存单器官对象、细胞类型数量和参数
  write.csv(as.data.frame(table(cell_type = obj$cell_type, sample = obj$sample)),
            file.path(group_dir, "cell_type_counts_by_replicate.csv"), row.names = FALSE)
  obj@misc$step14_parameters <- list(
    input = INPUT, counts_source = "Cell Ranger ARC raw",
    annotation_source = "Author cluster_names", normalization = "SCTransform v2",
    nfeatures = NFEATURES, npcs = N_PCS, dims = DIMS, resolutions = RESOLUTIONS,
    zero_RNA_cells_excluded = zero_cells
  )
  saveRDS(obj, file.path(group_dir, paste0(group, "_annotated.rds")))
  group_list[[group]] <- obj
  rm(obj, author_reference, p_author, p_replicates, p_clusters, p_tree, p_overview)
  gc()
}

# Step 14.8：保存8器官总列表；按器官名提取即可做后续分析
saveRDS(group_list, file.path(OUT_DIR, "annotated_list.rds"))
cell_count_summary <- do.call(rbind, cell_counts)
row.names(cell_count_summary) <- NULL
write.csv(cell_count_summary, file.path(OUT_DIR, "cell_count_summary.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(OUT_DIR, "sessionInfo.txt"))
cat("\nFinished:", OUT_DIR, "\n")
# 示例：seob <- group_list[["Culm"]]
# RNA counts/data用于表达分析；SCT/pca/umap用于本次降维和聚类。
