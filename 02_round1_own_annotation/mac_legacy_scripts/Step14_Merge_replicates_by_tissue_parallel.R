# ============================================================
# Step 14：合并同一组织/时期的 Rep1、Rep2，重新建立 RNA 聚类空间
#
# 本脚本仅用于 Seurat v5。
#
# 输入：Step 13 得到的 22 个单样本 Singlet Seurat 对象
# 输出：11 个组织/时期对象，供下一步使用作者 marker 注释
#
# 本步骤只做五件事：
# 14.1 读取 Step 13 对象
# 14.2 根据样本名建立 Rep1/Rep2 分组
# 14.3 合并同组重复
# 14.4 重新标准化、PCA、UMAP 和多 resolution 聚类
# 14.5 绘图并保存候选 cluster 对象
#
# Spikelet_s3、Spikelet_s4、Spikelet_s6 是不同时期，分别处理。
# 本步骤不寻找 marker、不注释细胞类型、不进行差异表达分析。
# ============================================================
rm(list = ls())
# 避免 11 个 R 进程中的矩阵运算再次各自占用很多线程
Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1"
)

library(Seurat)
library(ggplot2)
library(clustree)
library(future)
library(future.apply)

set.seed(1)

# ============================================================
# 路径和参数
# ============================================================

ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"

# 当前使用未经过 CellBender 的 Step 13 结果。
# 如果以后分析 CellBender 版本，只需修改下面两个路径。
INPUT_RDS <- file.path(
  ROOT, "results/step13_QC_DoubletFinder/all_samples_QC_DoubletFinder.rds"
)
OUT_DIR <- file.path(ROOT, "results/step14_merge_replicates")

WORKERS <- 11L
NFEATURES <- 2000L
N_PCS <- 50L
DIMS <- 1:30
RESOLUTIONS <- round(seq(0.1, 0.3, by = 0.05), 2)
PLOT_RESOLUTIONS <- c(0.1, 0.2, 0.3)

if (!all(PLOT_RESOLUTIONS %in% RESOLUTIONS)) {
  stop("PLOT_RESOLUTIONS 必须包含在 RESOLUTIONS 中")
}

# 只提高 future 允许传递的大对象上限，不会预先占用 400 GB 内存。
options(future.globals.maxSize = 400 * 1024^3)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)


# ============================================================
# Step 14.1：读取 Step 13 的 Singlet 对象列表
# ============================================================

seob_list <- readRDS(INPUT_RDS)
samples <- names(seob_list)

if (is.null(samples) || any(samples == "")) {
  stop("Step 13 对象列表必须带有样本名称")
}

print(data.frame(
  sample = samples,
  cells = sapply(seob_list, ncol),
  row.names = NULL
))


# ============================================================
# Step 14.2：根据样本名建立 Rep1/Rep2 分组
#
# 例如：
# Culm_Rep1 + Culm_Rep2                     -> Culm
# Spikelet_s3_Rep1 + Spikelet_s3_Rep2       -> Spikelet_s3
# ============================================================

if (!all(grepl("_Rep[12]$", samples))) {
  stop("所有样本名都必须以 _Rep1 或 _Rep2 结尾")
}

sample_info <- data.frame(
  sample = samples,
  group = sub("_Rep[12]$", "", samples),
  replicate = sub("^.*_(Rep[12])$", "\\1", samples),
  stringsAsFactors = FALSE
)

if (any(table(sample_info$group, sample_info$replicate) != 1L)) {
  stop("每个组织或时期必须各有一个 Rep1 和一个 Rep2")
}

samples_by_group <- split(sample_info$sample, sample_info$group)
write.csv(sample_info, file.path(OUT_DIR, "sample_groups.csv"), row.names = FALSE)
print(samples_by_group)

# 给每个细胞保留原始样本、重复和组织/时期信息。
# 合并后会从 counts 重新分析，因此删除单样本的标准化层和降维结果。
for (sample in samples) {
  cat("\nStep 14.2 |", sample, "\n")

  s <- seob_list[[sample]]
  DefaultAssay(s) <- "RNA"
  s$sample <- sample
  s$replicate <- sample_info$replicate[sample_info$sample == sample]
  s$analysis_group <- sample_info$group[sample_info$sample == sample]

  # 删除 Step 13 的单样本聚类列，避免它们混入新的 clustree。
  old_cluster_columns <- grep(
    "^RNA_snn_res\\.",
    colnames(s[[]]),
    value = TRUE
  )
  s@meta.data[old_cluster_columns] <- NULL
  s$seurat_clusters <- NULL

  s <- DietSeurat(
    s,
    assays = "RNA",
    layers = list(RNA = "counts"),
    dimreducs = NULL,
    graphs = NULL
  )

  seob_list[[sample]] <- s
}


# ============================================================
# Step 14.3：合并同组的 Rep1、Rep2
#
# merge 用普通循环完成，后面的主要计算步骤并行运行。
# merge 是把两批细胞放进同一个对象，不会把两个重复的 counts 相加。
# ============================================================

group_list <- list()

for (group in names(samples_by_group)) {
  cat("\nStep 14.3 |", group, "\n")

  sample_names <- samples_by_group[[group]]
  rep1_name <- sample_names[grepl("_Rep1$", sample_names)]
  rep2_name <- sample_names[grepl("_Rep2$", sample_names)]

  obj <- merge(
    x = seob_list[[rep1_name]],
    y = seob_list[[rep2_name]],
    add.cell.ids = c(rep1_name, rep2_name),
    merge.data = FALSE,
    merge.dr = FALSE,
    project = group
  )

  # Seurat v5：将 Rep1、Rep2 的 counts layers 合成一个 counts layer。
  obj <- JoinLayers(obj, assay = "RNA")

  group_list[[group]] <- obj
}

rm(seob_list)
gc()

plan(multisession, workers = min(WORKERS, length(group_list)))

# parallel_map() 与 lapply() 用法相同，只是各组织/时期会同时运行。
parallel_map <- function(x, fun) {
  future_lapply(
    x,
    fun,
    future.seed = 1,
    future.packages = "Seurat",
    future.scheduling = Inf
  )
}

# ============================================================
# Step 14.4：在合并后的共同空间重新进行 RNA 分析
# ============================================================

# Step 14.4.1：标准化、高变基因、Scale 和 PCA
group_list <- parallel_map(
  group_list,
  function(obj) {
    group <- as.character(obj$analysis_group[1])
    cat("\nStep 14.4.1 |", group, "\n")

    obj <- NormalizeData(obj, verbose = FALSE)
    obj <- FindVariableFeatures(
      obj,
      selection.method = "vst",
      nfeatures = NFEATURES,
      verbose = FALSE
    )
    obj <- ScaleData(obj, verbose = FALSE)
    obj <- RunPCA(obj, npcs = N_PCS, seed.use = 1, verbose = FALSE)
    obj
  }
)

# Step 14.4.2：邻居图和 UMAP
group_list <- parallel_map(
  group_list,
  function(obj) {
    group <- as.character(obj$analysis_group[1])
    cat("\nStep 14.4.2 |", group, "\n")

    obj <- FindNeighbors(
      obj,
      reduction = "pca",
      dims = DIMS,
      verbose = FALSE
    )
    obj <- RunUMAP(
      obj,
      reduction = "pca",
      dims = DIMS,
      umap.method = "uwot",
      metric = "cosine",
      seed.use = 1,
      verbose = FALSE
    )
    obj
  }
)

# Step 14.4.3：生成并保留多个 resolution 的候选 cluster
#
# 每次 FindClusters 都会在 meta.data 中新增一列：
# RNA_snn_res.0.1、RNA_snn_res.0.15、RNA_snn_res.0.2、
# RNA_snn_res.0.25、RNA_snn_res.0.3。
# 这些列都会随下面的 RDS 文件一起保存，之后可以自行选择。
group_list <- parallel_map(
  group_list,
  function(obj) {
    group <- as.character(obj$analysis_group[1])
    cat("\nStep 14.4.3 |", group, "\n")

    for (resolution in RESOLUTIONS) {
      obj <- FindClusters(
        obj,
        resolution = resolution,
        random.seed = 1,
        verbose = FALSE
      )
    }
    obj
  }
)

plan(sequential)
gc()


# ============================================================
# Step 14.5：绘图并保存候选 cluster 对象
# ============================================================

for (group in names(group_list)) {
  cat("\nStep 14.5 |", group, "\n")

  obj <- group_list[[group]]
  group_dir <- file.path(OUT_DIR, group)
  dir.create(group_dir, recursive = TRUE, showWarnings = FALSE)

  cluster_columns <- grep(
    "^RNA_snn_res\\.",
    colnames(obj[[]]),
    value = TRUE
  )
  if (length(cluster_columns) == 0) {
    stop(group, " 没有保存任何候选 resolution")
  }

  # 检查 Rep1、Rep2 在共同 UMAP 空间中的分布。
  ggsave(
    file.path(group_dir, "UMAP_by_sample.pdf"),
    DimPlot(obj, group.by = "sample"),
    width = 7,
    height = 6
  )

  # clustree 使用上面的 RNA_snn_res.* 列展示 cluster 的分裂关系。
  ggsave(
    file.path(group_dir, "PCA_elbow.pdf"),
    ElbowPlot(obj, ndims = N_PCS),
    width = 7,
    height = 5
  )
  ggsave(
    file.path(group_dir, "clustree.pdf"),
    clustree(obj, prefix = "RNA_snn_res.") + ggtitle(group),
    width = 7,
    height = 9
  )

  # 单独绘制 0.1、0.2、0.3；0.15、0.25 仍保存在对象和 clustree 中。
  for (resolution in PLOT_RESOLUTIONS) {
    cluster_column <- paste0("RNA_snn_res.", resolution)
    p <- DimPlot(
      obj,
      group.by = cluster_column,
      label = TRUE,
      repel = TRUE
    )

    ggsave(
      file.path(group_dir, paste0("UMAP_res_", resolution, ".pdf")),
      p,
      width = 7,
      height = 6
    )
  }

  saveRDS(
    obj,
    file.path(group_dir, paste0(group, "_resolution_candidates.rds"))
  )
}

saveRDS(
  group_list,
  file.path(OUT_DIR, "all_tissues_resolution_candidates.rds")
)

cat("\nStep 14 finished:", OUT_DIR, "\n")
cat("下一步：用作者 marker 比较候选 resolution，并给 cluster 注释细胞类型。\n")
