# ============================================================
# Step 22：八器官联合图谱，以及一个器官的重点基因 peak-gene 分析
# 联合空间参考作者04/05；LinkPeaks为补充分析，不是作者07已有的完整步骤。
# 细胞类型来自Step15，不强制聚类数量，也不重新覆盖RNA的cluster。
# ============================================================
rm(list = ls())
library(Seurat)
library(Signac)
library(ggplot2)
library(GenomicRanges)
library(patchwork)

ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"
OUT_DIR <- file.path(ROOT, "results/step22_joint_atlas_peak_gene")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
future::plan("sequential")
set.seed(1)

# 不默认把器官差异当作批次消除。
# 若专门复现作者05的展示，可改为"tissue"；该设置会调整器官相关变异。
HARMONY_GROUP <- NULL
N_PCS <- 30L
RNA_DIMS <- 1:30
ATAC_DIMS <- 2:30

# ============================================================
# Step 22.1：合并共同peak量化后的对象，建立八器官全局空间
# 这里使用Step20对象。chromVAR在不同器官内单独计算的z分数不直接合并比较。
# ============================================================
multiome_list <- readRDS(file.path(ROOT, "results/step20_atac_qc_wnn/multiome_list.rds"))
alldata <- merge(
  x = multiome_list[[1]], y = multiome_list[-1],
  merge.data = FALSE, merge.dr = FALSE
)
DefaultAssay(alldata) <- "RNA"
alldata <- JoinLayers(alldata, assay = "RNA")
alldata <- NormalizeData(alldata, assay = "RNA", verbose = FALSE)
alldata <- FindVariableFeatures(alldata, nfeatures = 2000, verbose = FALSE)
alldata <- ScaleData(alldata, verbose = FALSE)
alldata <- RunPCA(alldata, npcs = N_PCS, seed.use = 1, verbose = FALSE)
DefaultAssay(alldata) <- "ATAC"
alldata <- RunTFIDF(alldata)
alldata <- FindTopFeatures(alldata, min.cutoff = "q0")
alldata <- RunSVD(alldata, n = N_PCS, reduction.name = "lsi")

# ============================================================
# Step 22.2：可选Harmony，然后WNN
# Harmony处理低维坐标；不会改写原始RNA/ATAC counts。
# ============================================================
reductions <- list("pca", "lsi")
if (!is.null(HARMONY_GROUP)) {
  library(harmony)
  DefaultAssay(alldata) <- "RNA"
  alldata <- RunHarmony(
    alldata, group.by.vars = HARMONY_GROUP,
    reduction.use = "pca", dims.use = RNA_DIMS,
    reduction.save = "harmony.rna", project.dim = FALSE
  )
  DefaultAssay(alldata) <- "ATAC"
  alldata <- RunHarmony(
    alldata, group.by.vars = HARMONY_GROUP,
    reduction.use = "lsi", dims.use = ATAC_DIMS,
    reduction.save = "harmony.atac", project.dim = FALSE
  )
  # harmony.atac只含原始LSI的2:30，因此在新坐标里使用1:29。
  reductions <- list("harmony.rna", "harmony.atac")
  ATAC_DIMS <- seq_along(ATAC_DIMS)
}
alldata <- FindMultiModalNeighbors(
  alldata, reduction.list = reductions, dims.list = list(RNA_DIMS, ATAC_DIMS)
)
alldata <- RunUMAP(
  alldata, nn.name = "weighted.nn", reduction.name = "wnn.umap",
  reduction.key = "wnnUMAP_", umap.method = "uwot", seed.use = 1, verbose = FALSE
)
alldata$tissue_celltype <- paste(alldata$tissue, alldata$cell_type, sep = " | ")
p1 <- DimPlot(alldata, reduction = "wnn.umap", group.by = "tissue")
p2 <- DimPlot(alldata, reduction = "wnn.umap", group.by = "cell_type")
p3 <- DimPlot(alldata, reduction = "wnn.umap", group.by = "sample")
ggsave(file.path(OUT_DIR, "eight_organs_WNN.pdf"), (p1 / p2 / p3), width = 18, height = 21)
DefaultAssay(alldata) <- "RNA"
saveRDS(alldata, file.path(OUT_DIR, "eight_organs_multiome.rds"))

# ============================================================
# Step 22.3：手动选择一个器官及重点基因，类似Step15的 samples[下标]
# 示例使用Culm的Procambium marker；可以改成hdWGCNA模块核心基因。
# 不建议首次就对全部基因运行LinkPeaks。
# ============================================================
samples <- names(multiome_list)
sample <- "Culm"            # 也可以改成 sample <- samples[数值]
TARGET_GENES <- c("LOC-Os01g41160")

# 从Step21读取：AddMotifs已提供LinkPeaks需要的GC/区域长度信息。
motif_list <- readRDS(file.path(ROOT, "results/step21_atac_motifs/multiome_list.rds"))
obj <- motif_list[[sample]]
stopifnot(!is.null(obj), all(TARGET_GENES %in% rownames(obj[["RNA"]])))
gene_coords <- GetTSSPositions(Annotation(obj[["ATAC"]]), biotypes = NULL)
use_gene_id <- !all(TARGET_GENES %in% gene_coords$gene_name)
gene_labels <- if (use_gene_id) gene_coords$gene_id else gene_coords$gene_name
if (!all(TARGET_GENES %in% gene_labels)) {
  stop("目标基因无法对应GTF的gene_name/gene_id，请先核对基因ID")
}
set.seed(1)
obj <- LinkPeaks(
  obj, peak.assay = "ATAC", expression.assay = "RNA",
  peak.slot = "counts", expression.slot = "data", method = "pearson",
  gene.coords = gene_coords, genes.use = TARGET_GENES, gene.id = use_gene_id,
  distance = 100000, min.cells = 10, pvalue_cutoff = 0.05, score_cutoff = 0.05
)
# 100kb是本次探索窗口，不是水稻通用最佳值，也不是作者07给出的参数。
gene_dir <- file.path(OUT_DIR, sample)
dir.create(gene_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(as.data.frame(Links(obj[["ATAC"]])), file.path(gene_dir, "peak_gene_links.csv"), row.names = FALSE)

for (gene in TARGET_GENES) {
  # 用明确的基因坐标定位区域，避免RAP ID和LOC基因名称混用。
  ann <- Annotation(obj[["ATAC"]])
  labels <- if (use_gene_id) ann$gene_id else ann$gene_name
  region <- range(ann[!is.na(labels) & labels == gene])
  p <- CoveragePlot(
    obj, assay = "ATAC", region = region, features = gene, expression.assay = "RNA",
    group.by = "cell_type", extend.upstream = 5000, extend.downstream = 5000,
    links = TRUE, annotation = TRUE
  )
  ggsave(file.path(gene_dir, paste0(gene, "_coverage.pdf")), p, width = 14, height = 12)
}
saveRDS(obj, file.path(gene_dir, "multiome_with_peak_gene_links.rds"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
