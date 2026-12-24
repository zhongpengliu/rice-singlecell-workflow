# ============================================================
# Step 14：承接 Step 13，合并同组重复，为作者 marker 注释准备对象
#
# 参考：03.Merging_duplicate_samples_within_the_same_tissue.R
# 论文：s41586-025-09251-0.pdf，Methods 的多组学处理部分（PDF 第 11 页）
# 原 03：单样本 marker/绘图 -> 合并重复 -> PCA/UMAP。
# 本版按你的要求跳过 FindAllMarkers 和由其结果生成的 top3 图。
# 后续使用作者 Supplementary Table 2 的 marker 检查表达并注释细胞。
# 本版补充：合并后的邻居图、候选聚类、clustree 和 barcode 对照表。
# 每个 Step 是一个独立小循环；不会重新进行 QC 或 DoubletFinder。
# merge 只把细胞放入同一个对象，保留 sample；不会将重复的 counts 相加。
# 后续组间差异表达按原始 sample + celltype 汇总 RNA counts，保留生物学重复。
#
# 当前只处理 RNA。论文的 ATAC、Harmony、WNN 在后续步骤进行。
# 本版承接你现有的 QC 结果，不等于严格复现论文：
# 论文使用 CellBender、至少 500 基因和 1000 UMI；
# 当前 Step 13 的输入路径和 200-8000 基因 + MAD 筛选与其存在差异。
# ============================================================

library(Seurat)
library(ggplot2)
library(clustree)
library(future)
library(future.apply)
library(parallelly)

plan(sequential)
Sys.setenv(
  OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1", BLIS_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1", OMP_THREAD_LIMIT = "1"
)
set.seed(1)

# ============================================================
# 路径和参数
# ============================================================

ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"
STEP13_DIR <- file.path(ROOT, "results/step13_QC_DoubletFinder")
INPUT_RDS <- file.path(STEP13_DIR, "all_samples_QC_DoubletFinder.rds")
OUT_DIR <- file.path(ROOT, "results/step14_merge_replicates")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

WORKERS <- 11L         # 普通步骤：最多同时处理 11 个样本/分组
HEAVY_WORKERS <- 4L    # 保存：最多同时写入 4 个对象，可调整
CORES <- min(64L, as.integer(parallelly::availableCores()))
options(future.globals.maxSize = 400 * 1024^3)
PACKAGES <- c("Seurat", "ggplot2", "clustree")

# ============================================================
# Step 14.1：读取已经去 Doublet 的各样本对象
# ============================================================

if (!file.exists(INPUT_RDS)) stop("找不到 Step 13 输出：", INPUT_RDS)
seob_list <- readRDS(INPUT_RDS)
samples <- names(seob_list)

if (!is.list(seob_list) || length(seob_list) == 0 ||
    is.null(samples) || anyDuplicated(samples) ||
    !all(vapply(seob_list, inherits, logical(1), what = "Seurat"))) {
  stop("输入必须是名称唯一、非空的 Seurat 对象列表")
}

WORKERS <- min(WORKERS, CORES, length(samples))
HEAVY_WORKERS <- min(HEAVY_WORKERS, WORKERS)
print(data.frame(sample = samples, cells = sapply(seob_list, ncol), row.names = NULL))

# ============================================================
# Step 14.2：按实际样本名分组，保留每个细胞的原始样本身份
#
# 只去掉末尾 _Rep1/_Rep2，保留组织名称和发育时期：
# Spikelet_s3_Rep1 + Spikelet_s3_Rep2 -> Spikelet_s3
# Spikelet_s3、Spikelet_s4、Spikelet_s6 是同一器官的不同发育时期。
# 不会把 Spikelet_s3、Spikelet_s4、Spikelet_s6 合成同一组。
# 按论文的四个穗时期，Spikelet_s3/s4/s6 分别对应 SP3/SP4/SP6，
# 不带时期后缀的 Spikelet 在下一步按 SP8 使用。
# SP 的生物学含义尚未核实，因此暂时保留原名称。
# ============================================================

if (!all(grepl("_Rep[12]$", samples))) {
  stop("有样本名不以 _Rep1 或 _Rep2 结尾，请核对分组")
}
sample_info <- data.frame(
  sample = samples,
  group = sub("_Rep[12]$", "", samples),
  stringsAsFactors = FALSE
)
if (any(table(sample_info$group) != 2L)) {
  stop("存在缺少一个重复的分组，请检查 sample_info")
}

groups <- unique(sample_info$group)
samples_by_group <- setNames(
  lapply(groups, function(group) sample_info$sample[sample_info$group == group]),
  groups
)
GROUP_WORKERS <- min(WORKERS, length(groups))
print(samples_by_group)
write.csv(sample_info, file.path(OUT_DIR, "sample_groups.csv"), row.names = FALSE)

for (sample in samples) {
  cat("\nStep 14.2 |", sample, "\n")
  s <- seob_list[[sample]]
  DefaultAssay(s) <- "RNA"
  if (!"doublet" %in% colnames(s[[]]) || anyNA(s$doublet) ||
      !all(as.character(s$doublet) == "Singlet")) {
    stop(sample, " 必须输入 Step 13.9 之后仅含 Singlet 的对象")
  }

  s$sample <- sample
  s$analysis_group <- sample_info$group[match(sample, sample_info$sample)]
  # 仅留存 Step 13 的当前聚类；合并后会重新聚类并选择 resolution。
  s$sample_cluster <- as.character(Idents(s))
  # 保留完整原始 barcode，例如 AAAC...-1，不能凭样本名猜 aggr 的数字后缀。
  s$barcode_original <- colnames(s)
  seob_list[[sample]] <- s
}

# ============================================================
# Step 14.3：同组 Rep1 + Rep2 合并（分组间并行）
# 22 个样本 -> 11 个组织/时期对象；不跨时期合并。
# merge.data = FALSE 后会重新 NormalizeData；merge.dr = FALSE 后重算 PCA。
# ============================================================

objects_by_group <- lapply(samples_by_group, function(x) seob_list[x])
plan(multisession, workers = GROUP_WORKERS)

alldata <- future_lapply(objects_by_group, function(object_list) {
  group <- as.character(object_list[[1]]$analysis_group[1])
  tryCatch({
    cat("\nStep 14.3 |", group, "\n")
    obj <- merge(
      x = object_list[[1]], y = object_list[-1],
      add.cell.ids = names(object_list),
      merge.data = FALSE, merge.dr = FALSE, project = group
    )
    if (inherits(obj[["RNA"]], "Assay5")) obj <- JoinLayers(obj, assay = "RNA")
    # merge 不保证保留各样本的自定义 misc；显式保存已有基因名映射。
    obj@misc$gene_name_maps <- lapply(object_list, function(s) s@misc$gene_name_map)

    if (ncol(obj) != sum(sapply(object_list, ncol)) || anyDuplicated(colnames(obj))) {
      stop("合并后的细胞数或细胞名称不符合预期")
    }
    group_dir <- file.path(OUT_DIR, group)
    dir.create(group_dir, recursive = TRUE, showWarnings = FALSE)

    # 后续 RNA + ATAC 配对时使用 sample + barcode_original 核对，
    # 它不是 Cell Ranger ARC aggr barcode 的自动转换表。
    write.csv(
      data.frame(cell = colnames(obj), sample = obj$sample,
                 barcode_original = obj$barcode_original, group = group),
      file.path(group_dir, "cell_barcode_map.csv"), row.names = FALSE
    )
    cat("Cells:", ncol(obj), "\n")
    obj
  }, error = function(e) {
    stop(paste("Step 14.3 |", group, "|", conditionMessage(e)), call. = FALSE)
  })
}, future.seed = 1, future.packages = PACKAGES, future.scheduling = Inf)

# ============================================================
# Step 14.4：合并后 Normalize + HVG + Scale + PCA（分组间并行）
# 本版仅合并 counts，因此需要 NormalizeData；高变基因/PCA 基于合并后的细胞。
# ============================================================

plan(multisession, workers = GROUP_WORKERS)

alldata <- future_lapply(alldata, function(obj) {
  group <- as.character(obj$analysis_group[1])
  tryCatch({
    cat("\nStep 14.4 |", group, "\n")
    DefaultAssay(obj) <- "RNA"
    obj <- NormalizeData(obj)
    obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)
    obj <- ScaleData(obj)
    obj <- RunPCA(obj, npcs = 50, seed.use = 1)
    if (ncol(Embeddings(obj, "pca")) < 50) stop("实际 PCA 不足 50 维")
    obj
  }, error = function(e) {
    stop(paste("Step 14.4 |", group, "|", conditionMessage(e)), call. = FALSE)
  })
}, future.seed = 1, future.packages = PACKAGES, future.scheduling = Inf)

# ============================================================
# Step 14.5：邻居图和 RNA UMAP（分组间并行）
# dims = 1:30 沿用原 03 的 RNA UMAP；不是论文最终 WNN UMAP。
# ============================================================

plan(multisession, workers = GROUP_WORKERS)

alldata <- future_lapply(alldata, function(obj) {
  group <- as.character(obj$analysis_group[1])
  tryCatch({
    cat("\nStep 14.5 |", group, "\n")
    obj <- FindNeighbors(obj, dims = 1:30)
    obj <- RunUMAP(obj, dims = 1:30, seed.use = 1)
    obj
  }, error = function(e) {
    stop(paste("Step 14.5 |", group, "|", conditionMessage(e)), call. = FALSE)
  })
}, future.seed = 1, future.packages = PACKAGES, future.scheduling = Inf)

# ============================================================
# Step 14.6：合并后重新扫描 resolution（分组间并行，本版补充）
# 清理继承的单样本 resolution 列，避免 clustree 混入旧结果；
# 原单样本 cluster 仍保存在 sample_cluster，并有 sample 标识。
# ============================================================

plan(multisession, workers = GROUP_WORKERS)

alldata <- future_lapply(alldata, function(obj) {
  group <- as.character(obj$analysis_group[1])
  tryCatch({
    cat("\nStep 14.6 |", group, "\n")
    old_columns <- grep("^RNA_snn_res\\.", colnames(obj[[]]), value = TRUE)
    for (column in old_columns) obj[[column]] <- NULL
    for (res in seq(0.1, 2, 0.2)) {
      obj <- FindClusters(obj, resolution = res, random.seed = 1)
    }
    obj
  }, error = function(e) {
    stop(paste("Step 14.6 |", group, "|", conditionMessage(e)), call. = FALSE)
  })
}, future.seed = 1, future.packages = PACKAGES, future.scheduling = Inf)

# ============================================================
# Step 14.7：保存各组的重复混合图、候选聚类和 clustree
# RNA UMAP 用于初步检查重复差异；论文的 ATAC QC 和重复相关性尚未在此完成。
# ============================================================

plan(multisession, workers = GROUP_WORKERS)

group_plot_files <- future_lapply(alldata, function(obj) {
  group <- as.character(obj$analysis_group[1])
  tryCatch({
    cat("\nStep 14.7 |", group, "\n")
    group_dir <- file.path(OUT_DIR, group)
    ggsave(file.path(group_dir, "UMAP_by_sample.pdf"),
           DimPlot(obj, reduction = "umap", group.by = "sample"),
           width = 7, height = 6)
    ggsave(file.path(group_dir, "PCA_elbow.pdf"),
           ElbowPlot(obj, ndims = 50), width = 7, height = 5)
    ggsave(file.path(group_dir, "clustree.pdf"),
           clustree(obj, prefix = "RNA_snn_res.") + ggtitle(group),
           width = 7, height = 9)

    for (res in c(0.5, 0.7, 0.9)) {
      p <- DimPlot(obj, reduction = "umap",
                   group.by = paste0("RNA_snn_res.", res), label = TRUE)
      ggsave(file.path(group_dir, paste0("UMAP_res_", res, ".pdf")),
             p, width = 7, height = 6)
    }
    group_dir
  }, error = function(e) {
    stop(paste("Step 14.7 |", group, "|", conditionMessage(e)), call. = FALSE)
  })
}, future.seed = 1, future.packages = PACKAGES, future.scheduling = Inf)

# ============================================================
# Step 14.8：保存组织/时期对象与总列表
# 当前 alldata 含候选聚类，尚未确定最终 resolution 或 cell type。
# ============================================================

plan(multisession, workers = min(HEAVY_WORKERS, GROUP_WORKERS))

rds_files <- future_lapply(alldata, function(obj) {
  group <- as.character(obj$analysis_group[1])
  tryCatch({
    cat("\nStep 14.8 |", group, "\n")
    output_file <- file.path(
      OUT_DIR, group, paste0(group, "_merged_resolution_candidates.rds")
    )
    saveRDS(obj, output_file)
    output_file
  }, error = function(e) {
    stop(paste("Step 14.8 |", group, "|", conditionMessage(e)), call. = FALSE)
  })
}, future.seed = 1, future.packages = PACKAGES, future.scheduling = Inf)

plan(sequential)

cell_summary <- do.call(rbind, lapply(alldata, function(obj) {
  counts <- table(obj$sample)
  data.frame(group = as.character(obj$analysis_group[1]),
             sample = names(counts), cells = as.integer(counts), row.names = NULL)
}))
print(cell_summary)
write.csv(cell_summary, file.path(OUT_DIR, "cells_per_group_and_sample.csv"),
          row.names = FALSE)
saveRDS(alldata, file.path(OUT_DIR, "all_tissues_resolution_candidates.rds"))
saveRDS(list(sample_info = sample_info),
        file.path(OUT_DIR, "Step14_parameters.rds"))

# 仅保留与旧脚本相同的文件格式，不代表原 04 可以直接运行：
# 原 04 还引用未定义的 allmerge.list/cluster_name/cellnames，需要后续衔接。
save(alldata, file = file.path(OUT_DIR, "alldata.Rdata"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
cat("\nFinished:", OUT_DIR, "\n")

# ============================================================
# Step 14.9：查看一个合并对象；结合作者 marker 的表达选择 resolution 并注释
# 这里仅查看，不改变 Idents；当前默认身份仍对应最后扫描的 1.9。
# ============================================================

group <- names(alldata)[1]
obj <- alldata[[group]]
print(DimPlot(obj, group.by = "sample"))
print(DimPlot(obj, group.by = "RNA_snn_res.0.5", label = TRUE))
print(DimPlot(obj, group.by = "RNA_snn_res.0.7", label = TRUE))
print(DimPlot(obj, group.by = "RNA_snn_res.0.9", label = TRUE))

# 后续注释准备：
# 1. 整理作者 Supplementary Table 2 的组织、细胞类型、基因 ID。
# 2. 对照 gene_name_maps 匹配基因名（例如 LOC_Os... 在对象中可能是 LOC-Os...）。
# 3. 用 DotPlot/FeaturePlot 检查多种 marker 的表达，再为本数据的 cluster 命名。
#    作者的 cluster 编号不能直接用作本数据的 cluster 注释。
# 4. 保存 celltype，同时保留 sample 和 analysis_group。
# 5. 组间差异表达使用 RNA counts，按 sample + celltype 汇总后分析；
#    同一个组的 Rep1、Rep2 若为独立生物学重复，必须作为不同样本保留。
