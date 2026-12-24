# ============================================================
# Step 20：8 个主器官的 ATAC QC 和 RNA + ATAC 联合空间
#
# 参考作者 04、05；沿用 Step15 的细胞类型，不重新注释。
# 每个步骤一个小循环，出错时可以看到步骤和器官名称。
# 最终对象：multiome_list；每个元素含 RNA、ATAC 和 cell_type。
# ============================================================
rm(list = ls())
library(Seurat)
library(Signac)
library(GenomicRanges)
library(rtracklayer)
library(Rsamtools)
library(ggplot2)
library(patchwork)
library(future)

ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"
ARC_DIR <- file.path(ROOT, "results/cellranger_arc")
OUT_DIR <- file.path(ROOT, "results/step20_atac_qc_wnn")

# 填写 cellranger-arc count --reference 使用的完整目录。
# 留空时，自动寻找 ROOT/reference 下唯一的 fasta/genome.fa。
REF_DIR <- ""
WORKERS <- 4L             # FeatureMatrix 的并行任务数，不是同时运行 4 个器官
NFEATURES <- 2000L        # RNA PCA 使用的高变基因数
N_PCS <- 30L
RNA_DIMS <- 1:30
ATAC_DIMS <- 2:30         # 仿作者跳过 LSI1；下面用 DepthCor 检查深度相关性

# ATAC 阈值需要结合下面保存的 QC 图选择，没有通用的“最佳值”。
# 初次运行只排除零 ATAC counts；NA 表示暂不按该指标过滤。
# 这些设置不代表论文最终 ATAC QC 阈值。
MIN_ATAC_COUNTS <- 1L
MIN_TSS <- NA_real_
MAX_NUCLEOSOME <- NA_real_

organs <- c(
  "Root", "Culm", "Leaf", "Flag_Leaf",
  "SAM", "Tiller_Bud", "SP", "Spikelet"
)
# SP = SP8；Spikelet = Seed。若分析全部11组，在这里加入 s3、s4、s6。

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
set.seed(1)
options(future.globals.maxSize = 100 * 1024^3)
plan(multisession, workers = WORKERS)

# ============================================================
# Step 20.1：读取 RNA 注释和同一份 ARC 参考
# ============================================================
annotated_list <- readRDS(file.path(
  ROOT, "results/step15_manual_annotation/annotated_list.rds"
))
stopifnot(all(organs %in% names(annotated_list)))
multiome_list <- annotated_list[organs]
rm(annotated_list)

if (REF_DIR == "") {
  candidates <- list.files(
    file.path(ROOT, "reference"), pattern = "^genome\\.fa$",
    recursive = TRUE, full.names = TRUE
  )
  candidates <- candidates[basename(dirname(candidates)) == "fasta"]
  if (length(candidates) != 1L) {
    stop("请填写 REF_DIR：cellranger-arc --reference 使用的完整目录")
  }
  REF_DIR <- dirname(dirname(candidates))
}
FASTA_FILE <- file.path(REF_DIR, "fasta/genome.fa")
GTF_FILE <- file.path(REF_DIR, "genes/genes.gtf")
if (!file.exists(GTF_FILE)) GTF_FILE <- paste0(GTF_FILE, ".gz")
stopifnot(file.exists(FASTA_FILE), file.exists(GTF_FILE))
if (!file.exists(paste0(FASTA_FILE, ".fai"))) indexFa(FASTA_FILE)
genome_ranges <- scanFaIndex(FASTA_FILE)

annotations <- import(GTF_FILE)
stopifnot(all(c("gene_id", "type") %in% colnames(mcols(annotations))))
annotations <- annotations[!is.na(annotations$gene_id)]
if (!"gene_name" %in% colnames(mcols(annotations))) {
  annotations$gene_name <- annotations$gene_id
}
if (!"transcript_id" %in% colnames(mcols(annotations))) {
  annotations$transcript_id <- annotations$gene_id
}
if (!"gene_biotype" %in% colnames(mcols(annotations))) {
  annotations$gene_biotype <- if ("gene_type" %in% colnames(mcols(annotations))) {
    annotations$gene_type
  } else {
    rep("unknown", length(annotations))
  }
}
# 与 Step13 的 Seurat 基因名称转换保持一致，不擅自改变染色体名。
annotations$gene_name <- gsub("_", "-", annotations$gene_name, fixed = TRUE)
annotations$gene_id <- gsub("_", "-", annotations$gene_id, fixed = TRUE)
missing_name <- is.na(annotations$gene_name) | annotations$gene_name == ""
annotations$gene_name[missing_name] <- annotations$gene_id[missing_name]
if (!all(as.character(seqnames(annotations)) %in% seqlevels(genome_ranges))) {
  stop("GTF 与 FASTA 的染色体名称不一致，请使用同一份 ARC 参考")
}
stopifnot(length(annotations) > 0)
tss_positions <- GetTSSPositions(annotations, biotypes = NULL)
stopifnot(length(tss_positions) > 0)
saveRDS(annotations, file.path(OUT_DIR, "gene_annotations.rds"))
writeLines(FASTA_FILE, file.path(OUT_DIR, "reference_fasta_path.txt"))

samples <- unique(unlist(lapply(multiome_list, function(obj) as.character(obj$sample))))

# ============================================================
# Step 20.2：统一16个样本的 peak 坐标
# 各样本 BED 的并集经 reduce 合并重叠区域，再重新计数。
# 不是只取所有样本共同识别出的交集，也不是将缺失区域直接补零。
# ============================================================
peak_list <- list()
for (sample in samples) {
  cat("\nStep 20.2 |", sample, "\n")
  peaks <- import(file.path(ARC_DIR, sample, "outs/atac_peaks.bed"))
  if (!all(as.character(seqnames(peaks)) %in% seqlevels(genome_ranges))) {
    stop(sample, "：BED 与 FASTA 的染色体名称不一致")
  }
  peak_list[[sample]] <- peaks
}
common_peaks <- reduce(unlist(GRangesList(peak_list), use.names = FALSE))
# 沿用 Signac 合并教程的区域长度限制；这是区域清理，不是细胞过滤。
common_peaks <- common_peaks[width(common_peaks) > 20 & width(common_peaks) < 10000]
stopifnot(length(common_peaks) > 0)
saveRDS(common_peaks, file.path(OUT_DIR, "common_peaks.rds"))
export(common_peaks, file.path(OUT_DIR, "common_peaks.bed"))
rm(peak_list)

# ============================================================
# Step 20.3：按样本条形码对应 fragments，给每个器官添加 ATAC
# ============================================================
for (organ in organs) {
  cat("\nStep 20.3 |", organ, "\n")
  obj <- multiome_list[[organ]]
  stopifnot(all(c("sample", "cell_type") %in% colnames(obj[[]])))
  stopifnot(!anyNA(obj$sample), !anyNA(obj$cell_type))
  obj$tissue <- organ
  fragment_list <- list()
  obj$ARC_FRiP <- NA_real_

  for (sample in unique(as.character(obj$sample))) {
    cat("  fragments |", sample, "\n")
    cells <- colnames(obj)[as.character(obj$sample) == sample]
    prefix <- paste0(sample, "_")
    if (!all(startsWith(cells, prefix))) stop(sample, "：细胞名不是 sample_barcode 格式")
    barcode <- substring(cells, nchar(prefix) + 1L)
    names(barcode) <- cells  # 名称=Seurat细胞名；值=原始fragments条形码

    fragment_list[[sample]] <- CreateFragmentObject(
      path = file.path(ARC_DIR, sample, "outs/atac_fragments.tsv.gz"),
      cells = barcode
    )
    metrics <- read.csv(file.path(ARC_DIR, sample, "outs/per_barcode_metrics.csv"))
    stopifnot(all(c("barcode", "atac_peak_region_fragments", "atac_fragments") %in% names(metrics)))
    hit <- match(unname(barcode), metrics$barcode)
    if (anyNA(hit)) stop(sample, "：部分 RNA 细胞不能对应 ARC barcode")
    # 这是 ARC 原始 peak 集合的 FRiP，与重新统计的 common peaks 区分开。
    frip <- 100 * metrics$atac_peak_region_fragments[hit] / metrics$atac_fragments[hit]
    obj@meta.data[cells, "ARC_FRiP"] <- frip
  }

  atac_counts <- FeatureMatrix(
    fragments = fragment_list, features = common_peaks,
    cells = colnames(obj), keep_all_features = TRUE,
    process_n = 2000, sep = c(":", "-")
  )
  atac_counts <- atac_counts[, colnames(obj), drop = FALSE]
  expected_peaks <- paste0(seqnames(common_peaks), ":", start(common_peaks), "-", end(common_peaks))
  stopifnot(identical(rownames(atac_counts), expected_peaks))
  obj[["ATAC"]] <- CreateChromatinAssay(
    counts = atac_counts, ranges = common_peaks,
    fragments = fragment_list, annotation = annotations,
    genome = seqinfo(genome_ranges), min.cells = 1, min.features = 0
  )
  # min.cells=1 只删除当前器官全部细胞都没有信号的区域，保留稀有 peaks。
  multiome_list[[organ]] <- obj
  rm(obj, atac_counts, fragment_list, metrics)
  gc()
}
saveRDS(multiome_list, file.path(OUT_DIR, "multiome_list_before_qc.rds"))

# ============================================================
# Step 20.4：ATAC QC、绘图，再按自己选定的阈值过滤
# 改阈值时可以读取上面的检查点，从本步重跑，无须重新统计 fragments。
# ============================================================
qc_summary <- list()
for (organ in organs) {
  cat("\nStep 20.4 |", organ, "\n")
  obj <- multiome_list[[organ]]
  DefaultAssay(obj) <- "ATAC"
  organ_dir <- file.path(OUT_DIR, organ)
  dir.create(organ_dir, recursive = TRUE, showWarnings = FALSE)

  # 沿用作者的核小体比例及 TSS 计算定义。
  # Signac>=1.17 已弃用但仍保留这两个函数，可能提示 deprecated；不隐藏提示。
  # 新 ATACqc 需要额外 fragtk，指标定义也不同，此处不悄悄替换。
  obj <- NucleosomeSignal(obj)
  obj <- TSSEnrichment(obj, tss.positions = tss_positions, fast = TRUE)
  p <- VlnPlot(
    obj, features = c("nCount_ATAC", "TSS.enrichment", "nucleosome_signal", "ARC_FRiP"),
    group.by = "sample", pt.size = 0, ncol = 2, layer = "counts"
  ) + plot_annotation(title = paste(organ, "| ATAC QC before filtering"))
  ggsave(file.path(organ_dir, "ATAC_QC.pdf"), p, width = 12, height = 8)
  write.csv(obj[[]], file.path(organ_dir, "cell_metadata_before_qc.csv"))

  keep <- obj$nCount_ATAC >= MIN_ATAC_COUNTS
  if (!is.na(MIN_TSS)) keep <- keep & is.finite(obj$TSS.enrichment) & obj$TSS.enrichment >= MIN_TSS
  if (!is.na(MAX_NUCLEOSOME)) keep <- keep & is.finite(obj$nucleosome_signal) & obj$nucleosome_signal <= MAX_NUCLEOSOME
  before <- table(obj$sample)
  obj <- subset(obj, cells = colnames(obj)[keep])
  if (ncol(obj) <= N_PCS || length(unique(obj$sample)) != 2L) {
    stop(organ, "：过滤后细胞不足，或丢失了一个重复，请检查 QC 阈值")
  }
  # 过滤细胞后再删除完全为零的 ATAC 行，避免 TF-IDF 的全零区域提示。
  counts <- LayerData(obj, assay = "ATAC", layer = "counts")
  obj[["ATAC"]] <- subset(obj[["ATAC"]], features = rownames(counts)[Matrix::rowSums(counts) > 0])
  after <- table(obj$sample)
  qc_summary[[organ]] <- data.frame(
    tissue = organ, sample = names(before),
    cells_before = as.numeric(before), cells_after = as.numeric(after[names(before)])
  )
  obj@misc$atac_qc_thresholds <- list(
    min_counts = MIN_ATAC_COUNTS, min_tss = MIN_TSS, max_nucleosome = MAX_NUCLEOSOME
  )
  multiome_list[[organ]] <- obj
}
saveRDS(multiome_list, file.path(OUT_DIR, "multiome_list_after_qc.rds"))
write.csv(do.call(rbind, qc_summary), file.path(OUT_DIR, "ATAC_QC_summary.csv"), row.names = FALSE)
plan(sequential)

# ============================================================
# Step 20.5：RNA PCA 和 ATAC LSI，分别建立空间
# QC 改变了细胞集合，因此从 counts 重新建立空间；不是反复叠加标准化。
# ============================================================
for (organ in organs) {
  cat("\nStep 20.5 |", organ, "\n")
  obj <- multiome_list[[organ]]
  DefaultAssay(obj) <- "RNA"
  obj <- JoinLayers(obj, assay = "RNA")
  obj <- NormalizeData(obj, assay = "RNA", verbose = FALSE)
  obj <- FindVariableFeatures(obj, nfeatures = NFEATURES, verbose = FALSE)
  obj <- ScaleData(obj, verbose = FALSE)
  obj <- RunPCA(obj, npcs = N_PCS, seed.use = 1, verbose = FALSE)
  obj <- RunUMAP(
    obj, reduction = "pca", dims = RNA_DIMS,
    reduction.name = "umap.rna", reduction.key = "rnaUMAP_",
    umap.method = "uwot", metric = "cosine", seed.use = 1, verbose = FALSE
  )
  DefaultAssay(obj) <- "ATAC"
  obj <- RunTFIDF(obj)
  obj <- FindTopFeatures(obj, min.cutoff = "q0")
  obj <- RunSVD(obj, n = N_PCS, reduction.name = "lsi")
  obj <- RunUMAP(
    obj, reduction = "lsi", dims = ATAC_DIMS,
    reduction.name = "umap.atac", reduction.key = "atacUMAP_",
    umap.method = "uwot", metric = "cosine", seed.use = 1, verbose = FALSE
  )
  ggsave(file.path(OUT_DIR, organ, "LSI_depth_correlation.pdf"), DepthCor(obj, assay = "ATAC", reduction = "lsi", n = N_PCS), width = 9, height = 5)
  multiome_list[[organ]] <- obj
}

# ============================================================
# Step 20.6：WNN 联合空间，用已有 cell_type 展示
# WNN 不等于批次校正；不调用 FindClusters，避免覆盖 RNA 的 seurat_clusters。
# ============================================================
for (organ in organs) {
  cat("\nStep 20.6 |", organ, "\n")
  obj <- multiome_list[[organ]]
  obj <- FindMultiModalNeighbors(
    obj, reduction.list = list("pca", "lsi"),
    dims.list = list(RNA_DIMS, ATAC_DIMS)
  )
  obj <- RunUMAP(
    obj, nn.name = "weighted.nn", reduction.name = "wnn.umap",
    reduction.key = "wnnUMAP_", umap.method = "uwot", seed.use = 1, verbose = FALSE
  )
  p1 <- DimPlot(obj, reduction = "umap.rna", group.by = "cell_type") + ggtitle("RNA")
  p2 <- DimPlot(obj, reduction = "umap.atac", group.by = "cell_type") + ggtitle("ATAC")
  p3 <- DimPlot(obj, reduction = "wnn.umap", group.by = "cell_type") + ggtitle("WNN")
  p4 <- DimPlot(obj, reduction = "wnn.umap", group.by = "sample") + ggtitle("WNN | Rep1/Rep2")
  p <- (p1 | p2) / (p3 | p4) + plot_annotation(title = organ)
  ggsave(file.path(OUT_DIR, organ, "RNA_ATAC_WNN.pdf"), p, width = 18, height = 12)
  DefaultAssay(obj) <- "RNA"
  multiome_list[[organ]] <- obj
}
saveRDS(multiome_list, file.path(OUT_DIR, "multiome_list.rds"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
cat("\nFinished:", file.path(OUT_DIR, "multiome_list.rds"), "\n")
