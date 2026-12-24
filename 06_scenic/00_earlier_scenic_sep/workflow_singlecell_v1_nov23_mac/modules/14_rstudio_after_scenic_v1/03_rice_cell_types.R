# After SCENIC | 水稻单细胞，按案例 03 的顺序在 RStudio 分段运行
# 输入：一个器官的原始 RNA、模块 09 的 GMT、模块 11 的 regulon 原名。
# 输出：单细胞 AUCell assay、表达与活性对照图、RAS 降维，以及完整的 Seurat RDS。

# 0. 路径和参数 ----
module <- "/public/home/liuzhongpeng/rice_singlecell_atlas_v1/workflow_singlecell/modules/14_rstudio_after_scenic_v1"
.libPaths(c(file.path(module, "Rlib"), .libPaths()))
library(Seurat)
library(AUCell)
library(ggplot2)
library(patchwork)

cfg <- yaml::read_yaml(file.path(module, "inputs.yaml"))
organ <- cfg$organ
regulon <- cfg$regulon
out <- file.path(cfg$output_root, organ)
if (file.exists(out)) stop("输出目录已存在；重复分析请在 inputs.yaml 改用新的 output_root：", out)
if (!dir.create(out, recursive = TRUE)) stop("无法创建输出目录：", out)

# 在 RStudio 显示，且将同一张图保存到当前器官的目录。
show_plot <- function(p, name, width = 12, height = 7) {
  if (interactive()) print(p)
  ggsave(file.path(out, paste0(name, ".png")), plot = p, width = width, height = height, dpi = 180)
}

# 1. 导入 Seurat 对象，查看已有的细胞类型和 UMAP ----
seu <- readRDS(cfg$seurat_rds)[[organ]]
DefaultAssay(seu) <- "RNA"
stopifnot("umap" %in% Reductions(seu), all(c("cell_type", "sample") %in% names(seu[[]])))
print(table(seu$cell_type, seu$sample, useNA = "ifany"))
show_plot(DimPlot(seu, reduction = "umap", group.by = "cell_type", label = TRUE),
          "01_cell_types")

# 2. 导入 GMT，整理成一个 regulon 对应一组基因的 list ----
gmt <- strsplit(readLines(cfg$gmt), "\t", fixed = TRUE)
regulon.list <- lapply(gmt, function(row) unique(row[-c(1, 2)]))
gmt.names <- vapply(gmt, `[[`, character(1), 1)
# GMT 用 TF(21g) 标记集合大小；从同批次汇总表取回真实的 TF(+) 或 TF(-)。
info <- read.delim(cfg$regulon_summary, check.names = FALSE)
key <- paste0(info$TF, "(", info$n_targets, "g)")
stopifnot(!anyDuplicated(gmt.names), !anyDuplicated(key[key %in% gmt.names]), all(gmt.names %in% key))
names(regulon.list) <- info$regulon[match(gmt.names, key)]
tf <- info$TF[match(regulon, info$regulon)]
stopifnot(regulon %in% names(regulon.list), tf %in% rownames(seu[["RNA"]]))
print(summary(lengths(regulon.list)))
saveRDS(regulon.list, file.path(out, "03-1.rice.regulons.rds"))

# 3. 用 R 版 AUCell 给原始细胞评分，写入 Seurat 的 AUCell assay ----
# 和案例一样，按 RNA counts 给基因排序，按 500 个细胞分批，使用全部 RNA 基因。
# Seurat v5 用 LayerData 读取 counts；这里沿用项目 06 的单 counts 层输入约定。
stopifnot(identical(as.character(Layers(seu[["RNA"]], search = "^counts($|\\.)")), "counts"))
counts <- LayerData(seu, assay = "RNA", layer = "counts")
detected <- Matrix::colSums(counts > 0)
seu$RNA_detected <- detected[colnames(seu)]
print(summary(seu$RNA_detected))
# 全零细胞没有可评分的表达信息。其余细胞保留；低于排名窗口的细胞记录在 metadata。
if (any(detected == 0)) seu <- subset(seu, cells = names(detected)[detected > 0])
counts <- counts[, colnames(seu), drop = FALSE]
auc.rank <- ceiling(0.05 * nrow(counts))
seu$below_auc_window <- seu$RNA_detected < auc.rank
genesets <- lapply(regulon.list, intersect, y = rownames(counts))
genesets <- genesets[lengths(genesets) >= 10]
stopifnot(regulon %in% names(genesets))
set.seed(1)
batches <- split(seq_len(ncol(counts)), ceiling(seq_len(ncol(counts)) / 500))
auc <- do.call(cbind, lapply(batches, function(i) {
  rankings <- AUCell_buildRankings(counts[, i, drop = FALSE], plotStats = FALSE, verbose = FALSE)
  getAUC(AUCell_calcAUC(genesets, rankings, aucMaxRank = auc.rank, verbose = FALSE))
}))
auc <- auc[, colnames(seu), drop = FALSE]
seu[["AUCell"]] <- CreateAssayObject(data = auc)
write.csv(t(auc), file.path(out, "cell_AUC.csv"))
print(dim(auc))  # 行是 regulon，列是原始细胞

# 4. 在相同 UMAP 坐标上比较同一 TF 的活性与表达；按样本分面 ----
# sample 是样本编号，cell_type 是水稻细胞类型。
DefaultAssay(seu) <- "AUCell"
p1 <- FeaturePlot(seu, features = regulon, reduction = "umap", split.by = "sample")
v1 <- VlnPlot(seu, features = regulon, group.by = "cell_type", split.by = "sample", pt.size = 0)
DefaultAssay(seu) <- "RNA"
seu <- NormalizeData(seu, verbose = FALSE)
p2 <- FeaturePlot(seu, features = tf, reduction = "umap", split.by = "sample")
v2 <- VlnPlot(seu, features = tf, group.by = "cell_type", split.by = "sample", pt.size = 0)
show_plot(p1 / p2, "02_TF_activity_and_expression", height = 9)
show_plot(v1 / v2, "03_violin_activity_and_expression", height = 9)

# 5. 用 RAS 计算 UMAP，与原始 UMAP 对照 ----
DefaultAssay(seu) <- "AUCell"
features <- rownames(auc)[apply(auc, 1, sd) > 0]
stopifnot(length(features) >= 3)
seu <- RunUMAP(seu, features = features, metric = "correlation", seed.use = 1,
               reduction.name = "umapRAS", reduction.key = "rasUMAP_")
# 每次在同一种嵌入上分别按 cell_type 和 sample 着色。
panel <- function(reduction, group) DimPlot(seu, reduction = reduction, group.by = group)
show_plot((panel("umap", "cell_type") | panel("umapRAS", "cell_type")) /
          (panel("umap", "sample") | panel("umapRAS", "sample")), "04_original_vs_RAS", height = 10)

# 6. 用 RAS 计算 PCA；查看 PC1、PC2 在不同细胞类型及样本的分布 ----
seu <- ScaleData(seu, features = features, verbose = FALSE)
seu <- RunPCA(seu, features = features, npcs = min(50, length(features) - 1, ncol(seu) - 1),
              reduction.name = "pcaRAS", reduction.key = "rasPC_", verbose = FALSE)
show_plot(panel("pcaRAS", "cell_type") | panel("pcaRAS", "sample"), "05_RAS_PCA")
show_plot(VlnPlot(seu, features = c("rasPC_1", "rasPC_2"), group.by = "cell_type",
                  split.by = "sample", pt.size = 0, ncol = 1), "06_PC1_PC2", height = 9)

# 7. 案例末尾的两种探索：增大邻居数、改用 RNA 高变基因 ----
seu <- RunUMAP(seu, features = features, metric = "correlation", seed.use = 1,
               n.neighbors = min(500L, ncol(seu) - 1L), min.dist = 0.05,
               reduction.name = "umapRAS2", reduction.key = "rasWide_")
show_plot((panel("umapRAS", "cell_type") | panel("umapRAS2", "cell_type")) /
          (panel("umapRAS", "sample") | panel("umapRAS2", "sample")), "07_RAS_neighbors", height = 10)
DefaultAssay(seu) <- "RNA"
if (!length(VariableFeatures(seu))) seu <- FindVariableFeatures(seu, verbose = FALSE)
seu <- RunUMAP(seu, features = VariableFeatures(seu), metric = "correlation", seed.use = 1,
               reduction.name = "umapHVG", reduction.key = "hvgUMAP_")
show_plot((panel("umapHVG", "cell_type") | panel("umapRAS", "cell_type")) /
          (panel("umapHVG", "sample") | panel("umapRAS", "sample")), "08_HVG_vs_RAS", height = 10)

# 8. 保存带有 RNA、AUCell 和各个降维结果的对象，便于下次从这里继续 ----
saveRDS(seu, file.path(out, "03-2.rice.seurat.aucell.rds"))
message("完成。查看 ", out)
