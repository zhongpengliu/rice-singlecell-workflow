# ============================================================
# Step 13：CellBender counts 的 Seurat v5 QC 和 DoubletFinder
# 参考教程：202 / 203 / 207；根据水稻数据调整 QC 和输入路径。
# 输入：各样本 cellbender_output_filtered_seurat.h5。
# 每次处理一个建库样本；Rep1、Rep2 在第14步才合并。
# ============================================================

rm(list = ls())
library(Seurat)
library(DoubletFinder)
library(ggplot2)
library(patchwork)
library(future)

if (packageVersion("Seurat") < "5.0.0") stop("需要 Seurat v5")
options(Seurat.object.assay.version = "v5")
plan(sequential)
set.seed(1)

# Step 13.0：路径和参数
ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"
DATA_DIR <- file.path(ROOT, "results/cellbender_qc")
OUT_DIR <- file.path(ROOT, "results/analysis_2026/step13_QC_DoubletFinder_cellbender")
RATE_FILE <- file.path(
  ROOT, "author_code/Single_cell_multiomics_in_rice/data/double_rate.txt"
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

MIN_CELLS <- 3L       # 基因过滤：不按阳性细胞数提前删除稀有 marker
MIN_FEATURES <- 200L  # 建对象时的初步细胞过滤
MIN_GENES <- 500L     # 最终 QC 的最低基因数
MAX_GENES <- 8000L    # 沿用原代码：基因数必须小于此值
MIN_UMI <- 500L
MAD_MULTIPLIER <- 3
N_PCS <- 50L
DIMS <- 1:30
DF_RESOLUTION <- 0.5  # 临时聚类，仅用于同型双胞比例估计

# 沿用原脚本的经验 rate 表；rate 的单位是百分比。
dcell_rate <- read.delim(RATE_FILE)
dcell_rate <- dcell_rate[order(dcell_rate$cells), ]

samples <- sort(basename(list.dirs(DATA_DIR, recursive = FALSE)))
if (length(samples) != 22L) stop("输入目录应包含22个样本，请检查 DATA_DIR")

seob_list <- list()
summary_list <- list()
capture.output(sessionInfo(), file = file.path(OUT_DIR, "sessionInfo.txt"))

# 一个循环依次完成各样本的全部步骤，方便逐段理解。
for (sample in samples) {
  cat("\n========== Step 13 |", sample, "==========\n")
  sample_dir <- file.path(OUT_DIR, sample)
  dir.create(sample_dir, recursive = TRUE, showWarnings = FALSE)

  # Step 13.1：读取CellBender去背景后的counts，不是标准化表达值
  input_h5 <- file.path(
    DATA_DIR, sample, "outs/cellbender_output_filtered_seurat.h5"
  )
  if (!file.exists(input_h5)) stop(sample, " 缺少输入：", input_h5)
  x <- Read10X_h5(input_h5)
  if (is.list(x)) x <- x[["Gene Expression"]]
  if (is.null(x)) stop(sample, " 缺少 Gene Expression 矩阵")
  cells_input <- ncol(x)
  genes_in_matrix <- nrow(x)  # 基因行数，可能包括全零基因
  genes_expressed <- sum(Matrix::rowSums(x) > 0)  # 至少一个条形码有表达
  cat("CellBender条形码 =", cells_input, "| 基因行数 =", genes_in_matrix,
      "| 有表达的基因数 =", genes_expressed, "\n")

  # 保存名称对应关系；Seurat 会把下划线改成短横线。
  gene_name_map <- data.frame(
    input_gene = rownames(x),
    seurat_gene = gsub("_", "-", rownames(x), fixed = TRUE)
  )
  if (anyDuplicated(gene_name_map$seurat_gene)) {
    stop(sample, " 基因名称转换后存在重复，请先检查H5中的feature名称")
  }
  rownames(x) <- gene_name_map$seurat_gene

  s <- CreateSeuratObject(
    counts = x, project = sample,
    min.cells = MIN_CELLS, min.features = MIN_FEATURES
  )
  s$samples <- sample
  s$sample <- sample
  s$replicate <- sub("^.*_", "", sample)
  s$analysis_group <- sub("_Rep[0-9]+$", "", sample)
  s@misc$gene_name_map <- gene_name_map
  s@misc$counts_source <- list(method = "CellBender", input_file = input_h5)
  rm(x)
  cells_created <- ncol(s)

  p_before <- VlnPlot(
    s, features = c("nCount_RNA", "nFeature_RNA"),
    assay = "RNA", layer = "counts", pt.size = 0, ncol = 2
  ) + plot_annotation(title = paste(sample, "| QC before"))

  # Step 13.2：沿用原来的宽松基因范围 + MAD 过滤
  s <- subset(s, subset = nFeature_RNA > 200 & nFeature_RNA < MAX_GENES)
  if (ncol(s) == 0) stop(sample, " 初步基因数过滤后没有细胞")

  count_median <- median(s$nCount_RNA)
  count_mad <- mad(s$nCount_RNA)
  feature_median <- median(s$nFeature_RNA)
  feature_mad <- mad(s$nFeature_RNA)

  keep <- s$nCount_RNA >= count_median - MAD_MULTIPLIER * count_mad &
    s$nCount_RNA <= count_median + MAD_MULTIPLIER * count_mad &
    s$nFeature_RNA >= feature_median - MAD_MULTIPLIER * feature_mad &
    s$nFeature_RNA <= feature_median + MAD_MULTIPLIER * feature_mad
  s <- subset(s, cells = colnames(s)[keep])
  cells_after_mad <- ncol(s)

  # Step 13.2.2：追加论文下限，不替代上面的 MAD
  s <- subset(s, subset = nFeature_RNA >= MIN_GENES & nCount_RNA >= MIN_UMI)
  cells_after_qc <- ncol(s)
  if (cells_after_qc <= N_PCS) stop(sample, " QC后细胞不足，无法运行设定的PCA")

  p_after <- VlnPlot(
    s, features = c("nCount_RNA", "nFeature_RNA"),
    assay = "RNA", layer = "counts", pt.size = 0, ncol = 2
  ) + plot_annotation(title = paste(sample, "| QC after"))
  ggsave(
    file.path(sample_dir, "QC_before_after.pdf"),
    plot = p_before / p_after, width = 10, height = 8
  )

  # Step 13.3：采用 SCT 路线，从CellBender去背景后的 RNA counts 开始
  # SCTransform 默认使用 vst.flavor = "v2"，并建立 SCT assay。
  # 此路线不再额外运行 NormalizeData / FindVariableFeatures / ScaleData。
  # 使用默认 SCT 设置，与 DoubletFinder 内部的 SCT 预处理保持一致。
  s <- SCTransform(s, assay = "RNA", verbose = FALSE)
  s <- RunPCA(s, assay = "SCT", npcs = N_PCS, seed.use = 1, verbose = FALSE)
  if (ncol(Embeddings(s, "pca")) < max(DIMS)) {
    stop(sample, " 实际主成分不足，请检查高变基因和 QC")
  }

  # Step 13.4：临时聚类和 UMAP，用于双胞估计及查看分类位置
  s <- FindNeighbors(s, reduction = "pca", dims = DIMS, verbose = FALSE)
  s <- FindClusters(s, resolution = DF_RESOLUTION, random.seed = 1, verbose = FALSE)
  s <- RunUMAP(
    s, reduction = "pca", dims = DIMS,
    umap.method = "uwot", metric = "cosine", seed.use = 1, verbose = FALSE
  )

  # Step 13.5：单样本扫描 pK；SCT 路线必须使用 sct = TRUE
  sweep_result <- paramSweep(s, PCs = DIMS, sct = TRUE, num.cores = 1)
  sweep_stats <- summarizeSweep(sweep_result, GT = FALSE)
  pdf(file.path(sample_dir, "pK_default.pdf"), width = 7, height = 5)
  bcmvn <- find.pK(sweep_stats)
  dev.off()

  valid <- is.finite(bcmvn$BCmetric)
  if (!any(valid)) stop(sample, " 没有有效的 BCmetric，无法选择 pK")
  candidates <- bcmvn[valid, ]
  pK <- as.numeric(as.character(candidates$pK[which.max(candidates$BCmetric)]))
  if (!is.finite(pK) || pK <= 0) stop(sample, " pK 无效")
  write.csv(bcmvn, file.path(sample_dir, "pK_scan.csv"), row.names = FALSE)
  rm(sweep_result, sweep_stats)
  gc()

  # Step 13.6：沿用原脚本的双胞率估计，再做 homotypic 修正
  # 表内取 cells > 当前细胞数的第一行；超过表的范围时沿用7.6%。
  rate <- dcell_rate$rate[which(dcell_rate$cells > ncol(s))[1]]
  if (is.na(rate)) rate <- 7.6
  nExp <- round(ncol(s) * rate / 100)
  homotypic <- modelHomotypic(s$seurat_clusters)
  nExp_adj <- round(nExp * (1 - homotypic))
  cat("pK =", pK, "| rate (%) =", rate, "| adjusted nExp =", nExp_adj, "\n")

  # Step 13.7：直接用修正后的 nExp 运行一次 DoubletFinder
  # 当前 DoubletFinder 首次运行应传 NULL，不能照搬教程的 FALSE。
  if (nExp_adj > 0) {
    s <- doubletFinder(
      s, PCs = DIMS, pN = 0.25, pK = pK,
      nExp = nExp_adj, reuse.pANN = NULL, sct = TRUE
    )
    df_column <- paste("DF.classifications", 0.25, pK, nExp_adj, sep = "_")
    s$doublet <- s[[df_column, drop = TRUE]]
  } else {
    # 不向 DoubletFinder 传入0，避免函数的索引行为误标细胞。
    s$doublet <- "Singlet"
  }

  p_doublet <- DimPlot(s, group.by = "doublet", reduction = "umap") +
    ggtitle(paste(sample, "| DoubletFinder"))
  ggsave(file.path(sample_dir, "Doublet_UMAP.pdf"), p_doublet, width = 8, height = 6)

  doublet_count <- sum(s$doublet == "Doublet")
  summary_list[[sample]] <- data.frame(
    Sample = sample, Cells_input = cells_input,
    Genes_in_matrix = genes_in_matrix, Genes_expressed = genes_expressed,
    Cells_created = cells_created,
    Cells_after_MAD = cells_after_mad, Total = cells_after_qc,
    Singlet = sum(s$doublet == "Singlet"), Doublet = doublet_count,
    Doublet_percent = round(100 * doublet_count / cells_after_qc, 2),
    Rate_percent = rate, pK = pK, nExp = nExp,
    Homotypic = homotypic, nExp_adjusted = nExp_adj
  )
  write.csv(
    s[[]], file.path(sample_dir, "metadata_before_doublet_removal.csv")
  )

  # Step 13.8：只保留 Singlet；去掉临时降维和 SCT 表达数据
  s <- subset(s, cells = colnames(s)[s$doublet == "Singlet"])
  Idents(s) <- "orig.ident"
  old_clusters <- grep("^SCT_snn_res\\.", colnames(s[[]]), value = TRUE)
  for (column in c(old_clusters, "seurat_clusters")) s[[column]] <- NULL
  DefaultAssay(s) <- "RNA"
  s <- DietSeurat(
    s, assays = "RNA", layers = list(RNA = "counts"),
    dimreducs = NULL, graphs = NULL
  )

  s@misc$step13_parameters <- list(
    counts_source = "CellBender", input_file = input_h5,
    normalization_for_doubletfinder = "SCTransform (default v2)",
    min_cells = MIN_CELLS, min_genes = MIN_GENES, max_genes = MAX_GENES,
    min_umi = MIN_UMI, mad_multiplier = MAD_MULTIPLIER,
    count_median = count_median, count_mad = count_mad,
    feature_median = feature_median, feature_mad = feature_mad,
    PCs = DIMS, temporary_resolution = DF_RESOLUTION,
    pK = pK, rate_percent = rate, nExp = nExp,
    homotypic = homotypic, nExp_adjusted = nExp_adj
  )
  saveRDS(s, file.path(sample_dir, paste0(sample, "_QC_DoubletFinder.rds")))
  seob_list[[sample]] <- s
  rm(s, p_before, p_after, p_doublet)
  gc()
}

# Step 13.9：保存22个样本的 Singlet 列表和汇总表
doublet_summary <- do.call(rbind, summary_list)
row.names(doublet_summary) <- NULL
write.csv(
  doublet_summary, file.path(OUT_DIR, "all_samples_doublet_summary.csv"),
  row.names = FALSE
)
saveRDS(seob_list, file.path(OUT_DIR, "all_samples_QC_DoubletFinder.rds"))
cat("\nFinished:", OUT_DIR, "\n")
