# ============================================================
# Step 21：细胞类型特征 peaks、作者 motif 富集、chromVAR
# 参考作者07。每个器官内部比较；保留 Rep1/Rep2 和 Low_ 标签。
# 这里识别细胞类型特征，不是 Leaf/Flag 等条件的重复层面差异分析。
# ============================================================
rm(list = ls())
library(Seurat)
library(Signac)
library(Rsamtools)
library(TFBSTools)
library(ggplot2)
library(BiocParallel)

ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"
INPUT_DIR <- file.path(ROOT, "results/step20_atac_qc_wnn")
OUT_DIR <- file.path(ROOT, "results/step21_atac_motifs")
# 作者 motif 文件随代码仓库提供；如果目录不同，只修改这一行。
MOTIF_FILE <- file.path(ROOT, "author_code/data/rice.motif.pfmList2.Rds")
MIN_CELLS <- 20L             # 至少20个细胞才比较该类型
MAX_CELLS <- 300L            # 沿用作者：每组最多300细胞，控制计算量
N_BACKGROUND <- 50000L       # motif 背景区域数量，上限50000
RUN_CHROMVAR <- TRUE         # 不依赖已被新版Signac移除的 RunChromVAR

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
set.seed(1)
future::plan("sequential")
register(MulticoreParam(workers = 4L))  # Linux下chromVAR使用4个并行进程
if (RUN_CHROMVAR && !requireNamespace("chromVAR", quietly = TRUE)) {
  stop("请先在同一R环境安装：BiocManager::install('chromVAR')；或设置 RUN_CHROMVAR <- FALSE")
}

# ============================================================
# Step 21.1：读取联合对象、作者 motif 和自己的参考 FASTA
# ============================================================
multiome_list <- readRDS(file.path(INPUT_DIR, "multiome_list.rds"))
organs <- names(multiome_list)
pfm <- readRDS(MOTIF_FILE)
rice_genome <- FaFile(readLines(file.path(INPUT_DIR, "reference_fasta_path.txt"), n = 1))

# ============================================================
# Step 21.2：在开放区域中匹配作者 motif
# AddMotifs会同时计算GC含量，不需要再重复运行RegionStats。
# ============================================================
for (organ in organs) {
  cat("\nStep 21.2 |", organ, "\n")
  obj <- multiome_list[[organ]]
  obj <- AddMotifs(obj, assay = "ATAC", genome = rice_genome, pfm = pfm)
  multiome_list[[organ]] <- obj
  dir.create(file.path(OUT_DIR, organ), recursive = TRUE, showWarnings = FALSE)
}
saveRDS(multiome_list, file.path(OUT_DIR, "multiome_list_with_motifs.rds"))

# ============================================================
# Step 21.3：寻找每种细胞类型的特征开放 peaks
# LR = 逻辑回归；nCount_ATAC作为协变量考虑测序深度。
# Low_类型继续保存在对象中，但暂不用于确定细胞类型的特征比较。
# ============================================================
peak_results <- list()
for (organ in organs) {
  cat("\nStep 21.3 |", organ, "\n")
  obj <- multiome_list[[organ]]
  DefaultAssay(obj) <- "ATAC"
  Idents(obj) <- "cell_type"
  type_counts <- table(obj$cell_type)
  cell_types <- names(type_counts)[type_counts >= MIN_CELLS & !grepl("^Low_|^Unknown$|^Unassigned$", names(type_counts))]
  peak_results[[organ]] <- list()
  if (length(cell_types) < 2L) next

  for (cell_type in cell_types) {
    cat("  feature peaks |", cell_type, "\n")
    peaks <- FindMarkers(
      obj, assay = "ATAC", ident.1 = cell_type,
      ident.2 = setdiff(cell_types, cell_type),
      test.use = "LR", latent.vars = "nCount_ATAC",
      only.pos = TRUE, logfc.threshold = 0.05,
      max.cells.per.ident = MAX_CELLS, random.seed = 1, verbose = FALSE
    )
    peaks$peak <- rownames(peaks)
    peaks$cell_type <- rep(cell_type, nrow(peaks))
    peak_results[[organ]][[cell_type]] <- peaks
  }
  tab <- do.call(rbind, peak_results[[organ]])
  write.csv(tab, file.path(OUT_DIR, organ, "celltype_feature_peaks.csv"), row.names = FALSE)
}
saveRDS(peak_results, file.path(OUT_DIR, "celltype_feature_peaks.rds"))

# ============================================================
# Step 21.4：用匹配GC含量的背景进行motif富集
# 作者有不足10个peaks时取top300的探索分支；这里不把不显著peaks混进来。
# ============================================================
motif_results <- list()
for (organ in organs) {
  cat("\nStep 21.4 |", organ, "\n")
  obj <- multiome_list[[organ]]
  motif_results[[organ]] <- list()
  if (length(peak_results[[organ]]) == 0L) next
  DefaultAssay(obj) <- "ATAC"
  Idents(obj) <- "cell_type"
  meta_feature <- obj[["ATAC"]][[]]
  open_peaks <- AccessiblePeaks(obj, idents = names(peak_results[[organ]]))
  open_peaks <- open_peaks[is.finite(meta_feature[open_peaks, "GC.percent"])]
  for (cell_type in names(peak_results[[organ]])) {
    cat("  motif enrichment |", cell_type, "\n")
    tab <- peak_results[[organ]][[cell_type]]
    top_peaks <- tab$peak[tab$p_val_adj < 0.05 & tab$avg_log2FC > 0.5]
    top_peaks <- intersect(top_peaks, open_peaks)
    if (length(top_peaks) < 10L) {
      message(organ, " | ", cell_type, "：显著peaks不足10个，暂不做motif富集")
      next
    }
    # 背景必须是候选区域的子集；取全体区域时GC匹配实际上不起作用。
    n_background <- min(N_BACKGROUND, floor(length(open_peaks) / 2))
    if (n_background < length(top_peaks)) {
      message(organ, " | ", cell_type, "：可用背景不足，暂不做motif富集")
      next
    }
    background <- MatchRegionStats(
      meta.feature = meta_feature[open_peaks, , drop = FALSE],
      query.feature = meta_feature[top_peaks, , drop = FALSE],
      features.match = "GC.percent", n = n_background
    )
    motifs <- FindMotifs(obj, features = top_peaks, background = background)
    motifs$cell_type <- cell_type
    motif_results[[organ]][[cell_type]] <- motifs
  }
  if (length(motif_results[[organ]]) == 0L) next
  tab <- do.call(rbind, motif_results[[organ]])
  write.csv(tab, file.path(OUT_DIR, organ, "motif_enrichment.csv"), row.names = FALSE)
  # 每种类型显示排名最高的6个motif；表格保留所有结果供检查校正P值。
  top <- do.call(rbind, lapply(motif_results[[organ]], function(x) {
    x <- x[is.finite(x$fold.enrichment) & !is.na(x$p.adjust), , drop = FALSE]
    head(x[order(x$p.adjust), ], 6)
  }))
  if (nrow(top) == 0L) next
  p <- ggplot(top, aes(x = cell_type, y = motif.name)) +
    geom_point(aes(size = fold.enrichment, color = -log10(pmax(p.adjust, .Machine$double.xmin)))) +
    labs(title = paste(organ, "| motif enrichment"), x = NULL, y = NULL, color = "-log10(adj.P)") +
    theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path(OUT_DIR, organ, "motif_enrichment.pdf"), p, width = 12, height = 9)
}
saveRDS(motif_results, file.path(OUT_DIR, "motif_enrichment.rds"))

# ============================================================
# Step 21.5：chromVAR，每个细胞的motif可及性偏差分数
# 新版Signac没有RunChromVAR，所以直接使用chromVAR包，同作者的算法。
# addGCBias → 背景区域 → computeDeviations → deviationScores。
# 分数不是TF表达量，也不能单独证明TF实际结合或调控方向。
# ============================================================
if (RUN_CHROMVAR) {
  for (organ in organs) {
    cat("\nStep 21.5 |", organ, "\n")
    obj <- multiome_list[[organ]]
    counts <- LayerData(obj, assay = "ATAC", layer = "counts")
    motif_matrix <- GetMotifData(obj, assay = "ATAC", slot = "data")
    motif_matrix <- motif_matrix[rownames(counts), , drop = FALSE]
    cv <- SummarizedExperiment::SummarizedExperiment(
      assays = list(counts = counts), rowRanges = granges(obj[["ATAC"]])
    )
    cv <- chromVAR::addGCBias(cv, genome = rice_genome)
    background <- chromVAR::getBackgroundPeaks(cv)
    deviations <- chromVAR::computeDeviations(cv, annotations = motif_matrix, background_peaks = background)
    scores <- chromVAR::deviationScores(deviations)
    rownames(scores) <- make.unique(gsub("_", "-", colnames(motif_matrix), fixed = TRUE))
    obj[["chromvar"]] <- CreateAssayObject(data = scores)
    # 汇总每种细胞类型的平均z分数，保留Low_类型便于后续复查。
    mean_scores <- vapply(unique(as.character(obj$cell_type)), function(type) {
      rowMeans(scores[, obj$cell_type == type, drop = FALSE])
    }, FUN.VALUE = numeric(nrow(scores)))
    rownames(mean_scores) <- rownames(scores)
    write.csv(mean_scores, file.path(OUT_DIR, organ, "chromvar_mean_by_celltype.csv"))
    if (ncol(mean_scores) >= 2L) {
      top_motifs <- head(rownames(mean_scores)[order(apply(mean_scores, 1, sd), decreasing = TRUE)], 6)
      p <- VlnPlot(obj, assay = "chromvar", features = top_motifs, group.by = "cell_type", pt.size = 0, ncol = 2, layer = "data")
      ggsave(file.path(OUT_DIR, organ, "chromvar_top_variable_motifs.pdf"), p, width = 16, height = 10)
    }
    obj@misc$chromvar_status <- "completed"
    multiome_list[[organ]] <- obj
    # 每完成一个器官保存一次，以免后续出错丢失已算出的分数。
    saveRDS(obj, file.path(OUT_DIR, organ, "multiome_with_chromvar.rds"))
    rm(cv, deviations, scores, counts, motif_matrix)
    gc()
  }
}
saveRDS(multiome_list, file.path(OUT_DIR, "multiome_list.rds"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
cat("\nFinished:", file.path(OUT_DIR, "multiome_list.rds"), "\n")
