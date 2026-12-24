# ============================================================
# Step 17：作者式 Leaf 与 Flag leaf 联合分析
#
# 目的：
# 1. 用 SCTransform 和 IntegrateData 建立共同降维空间
# 2. 查看 Leaf 与 Flag leaf 的同类细胞是否重叠
# 3. 切回 RNA assay
# 4. 使用 NormalizeData 后的 RNA 表达运行 FindMarkers
#
# 注意：
# FindMarkers 是作者式细胞水平 Wilcoxon 检验，
# 不把 Rep1、Rep2 作为统计模型中的生物学重复。
# 本脚本适合复现和探索，正式统计建议另做 pseudobulk。
# ============================================================

rm(list = ls())

library(Seurat)
library(ggplot2)
library(patchwork)


# ============================================================
# Step 17.1：路径
# ============================================================

ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"

INPUT_RDS <- file.path(
  ROOT,
  "results/step15_manual_annotation/annotated_list.rds"
)

OUT_DIR <- file.path(
  ROOT,
  "results/step17_Leaf_Flag_author_style"
)

dir.create(
  OUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# Step 17.2：读取 Leaf 和 Flag_Leaf
# ============================================================

annotated_list <- readRDS(INPUT_RDS)

leaf <- annotated_list[["Leaf"]]
flag_leaf <- annotated_list[["Flag_Leaf"]]

leaf$tissue <- "Leaf"
flag_leaf$tissue <- "Flag_Leaf"

cat("Leaf 细胞数：", ncol(leaf), "\n")
cat("Flag leaf 细胞数：", ncol(flag_leaf), "\n")

print(table(leaf$sample, leaf$cell_type))
print(table(flag_leaf$sample, flag_leaf$cell_type))


# ============================================================
# Step 17.3：分别运行 SCTransform
#
# SCTransform 在各对象自己的 RNA counts 上运行。
# 它服务于后面的整合、PCA、UMAP 和聚类。
# ============================================================

leaf <- SCTransform(
  leaf,
  assay = "RNA",
  new.assay.name = "SCT",
  verbose = FALSE
)

flag_leaf <- SCTransform(
  flag_leaf,
  assay = "RNA",
  new.assay.name = "SCT",
  verbose = FALSE
)

leaf_flag_list <- list(
  Leaf = leaf,
  Flag_Leaf = flag_leaf
)


# ============================================================
# Step 17.4：寻找锚点并建立 integrated assay
# ============================================================

integration_features <- SelectIntegrationFeatures(
  object.list = leaf_flag_list,
  nfeatures = 3000
)

leaf_flag_list <- PrepSCTIntegration(
  object.list = leaf_flag_list,
  anchor.features = integration_features
)

leaf_flag_anchors <- FindIntegrationAnchors(
  object.list = leaf_flag_list,
  normalization.method = "SCT",
  anchor.features = integration_features,
  dims = 1:30
)

leaf_flag <- IntegrateData(
  anchorset = leaf_flag_anchors,
  normalization.method = "SCT",
  dims = 1:30
)


# ============================================================
# Step 17.5：在 integrated assay 中降维和聚类
# ============================================================

DefaultAssay(leaf_flag) <- "integrated"

leaf_flag <- RunPCA(
  leaf_flag,
  npcs = 50,
  seed.use = 1,
  verbose = FALSE
)

leaf_flag <- FindNeighbors(
  leaf_flag,
  reduction = "pca",
  dims = 1:30,
  verbose = FALSE
)

leaf_flag <- RunUMAP(
  leaf_flag,
  reduction = "pca",
  dims = 1:30,
  umap.method = "uwot",
  metric = "cosine",
  seed.use = 1,
  verbose = FALSE
)

leaf_flag <- FindClusters(
  leaf_flag,
  resolution = 0.3,
  random.seed = 1,
  verbose = FALSE
)

leaf_flag$leaf_flag_cluster <- leaf_flag$seurat_clusters


# ============================================================
# Step 17.6：保存共同空间的 UMAP
# ============================================================

p1 <- DimPlot(
  leaf_flag,
  reduction = "umap",
  group.by = "tissue"
) +
  ggtitle("Leaf and Flag leaf | tissue")

p2 <- DimPlot(
  leaf_flag,
  reduction = "umap",
  group.by = "cell_type",
  label = TRUE,
  repel = TRUE
) +
  ggtitle("Leaf and Flag leaf | cell type")

p3 <- DimPlot(
  leaf_flag,
  reduction = "umap",
  group.by = "cell_type",
  split.by = "tissue",
  ncol = 2
)

ggsave(
  filename = file.path(OUT_DIR, "Leaf_Flag_joint_UMAP.pdf"),
  plot = (p1 | p2) / p3,
  width = 16,
  height = 13,
  units = "in"
)


# ============================================================
# Step 17.7：切回 RNA assay 并重新标准化
#
# integrated assay 只用于共同空间。
# FindMarkers 使用 RNA assay 的标准化表达值。
# ============================================================

DefaultAssay(leaf_flag) <- "RNA"

# Seurat v5 合并后可能保留多个 RNA layer，先合成共同 layer。
if (inherits(leaf_flag[["RNA"]], "Assay5")) {
  leaf_flag <- JoinLayers(
    leaf_flag,
    assay = "RNA"
  )
}

leaf_flag <- NormalizeData(
  leaf_flag,
  assay = "RNA",
  verbose = FALSE
)


# ============================================================
# Step 17.8：选择一个共有细胞类型进行差异表达
#
# 当前建议先检查 Mesophyll。
# 如需比较其他高置信度共有细胞类型，只修改 CELL_TYPE。
# avg_log2FC > 0 表示 Flag_Leaf 表达更高。
# avg_log2FC < 0 表示 Leaf 表达更高。
# ============================================================

CELL_TYPE <- "Mesophyll"

cell_number_table <- table(
  leaf_flag$tissue,
  leaf_flag$cell_type
)

print(cell_number_table)

if (!CELL_TYPE %in% colnames(cell_number_table)) {
  stop("找不到细胞类型：", CELL_TYPE)
}

if (any(cell_number_table[, CELL_TYPE] == 0)) {
  stop(CELL_TYPE, " 没有同时出现在 Leaf 和 Flag_Leaf 中")
}

Idents(leaf_flag) <- "cell_type"

de_result <- FindMarkers(
  leaf_flag,
  assay = "RNA",
  ident.1 = "Flag_Leaf",
  ident.2 = "Leaf",
  group.by = "tissue",
  subset.ident = CELL_TYPE,
  test.use = "wilcox",
  min.pct = 0.25,
  logfc.threshold = 0.25
)

de_result$gene <- rownames(de_result)

de_result <- de_result[, c(
  "gene",
  setdiff(colnames(de_result), "gene")
)]

de_result <- de_result[
  order(de_result$p_val_adj, -abs(de_result$avg_log2FC)),
]


# ============================================================
# Step 17.9：保存
# ============================================================

write.csv(
  de_result,
  file.path(
    OUT_DIR,
    paste0(CELL_TYPE, "_Flag_Leaf_vs_Leaf_FindMarkers.csv")
  ),
  row.names = FALSE
)

saveRDS(
  leaf_flag,
  file.path(OUT_DIR, "Leaf_Flag_integrated.rds")
)

cat(
  "\nStep 17 finished。",
  "\n共同空间：Leaf_Flag_integrated.rds",
  "\n差异结果：", CELL_TYPE,
  "_Flag_Leaf_vs_Leaf_FindMarkers.csv",
  "\n结果目录：", OUT_DIR,
  "\n",
  sep = ""
)
