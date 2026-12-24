rm(list = ls())

# ============================================================
# Step 15.2：使用作者 marker 手动注释
#
# 输入：
# 1. Step 14 保存的 11 个组织/时期对象
# 2. Step 15.1 整理好的作者 marker
#
# 每次只选择一个组织/时期，绘制 UMAP、DotPlot 和 marker 表。
# 看完图以后，再手动决定 cluster 对应的细胞类型。
# ============================================================

library(Seurat)
library(ggplot2)
library(gridExtra)
library(patchwork)

ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"

group_list <- readRDS(file.path(
  ROOT,
  "results/step14_merge_replicates/all_tissues_resolution_candidates.rds"
))

author_markers <- readRDS(file.path(
  ROOT,
  "results/step15_author_markers/author_markers.rds"
))


# ============================================================
# 11 个组织/时期及其选定的 resolution
#
# samples[1] 是 Culm；想查看其他对象时只修改下面的下标。
# ============================================================

samples <- c(
  "Culm",
  "Flag_Leaf",
  "Leaf",
  "Root",
  "SAM",
  "Tiller_Bud",
  "SP",
  "Spikelet",
  "Spikelet_s3",
  "Spikelet_s4",
  "Spikelet_s6"
)

resolution <- c(
  Culm = 0.15,
  Flag_Leaf = 0.15,
  Leaf = 0.10,
  Root = 0.15,
  SAM = 0.10,
  Tiller_Bud = 0.20,
  SP = 0.20,
  Spikelet = 0.10,
  Spikelet_s3 = 0.10,
  Spikelet_s4 = 0.20,
  Spikelet_s6 = 0.10
)


# ============================================================
# 手动选择一个组织/时期
#
# samples[1] 代表 Culm
# samples[2] 代表 Flag_Leaf
# 依此类推
# ============================================================

sample <- samples[1]
seob <- group_list[[sample]]

# Step 14 使用 NormalizeData 标准化，所以这里使用 RNA assay。
ASSAY <- "RNA"
DefaultAssay(seob) <- ASSAY

# 读取这个组织/时期选定的 cluster。
resolution_value <- resolution[[sample]]
cluster_column <- paste0("RNA_snn_res.", resolution_value)
seob$seurat_clusters <- seob[[cluster_column, drop = TRUE]]
Idents(seob) <- "seurat_clusters"


# ============================================================
# 提取这个组织/时期对应的作者 marker
# ============================================================

marker_by_celltype <- author_markers$markers_by_group[[sample]]

marker_table <- data.frame(
  cell_type = names(marker_by_celltype),
  markers = vapply(
    marker_by_celltype,
    paste,
    collapse = ", ",
    FUN.VALUE = character(1)
  ),
  row.names = NULL
)

marker_list <- unique(unlist(marker_by_celltype, use.names = FALSE))

# 只绘制当前对象中实际存在的 marker。
missing_markers <- setdiff(marker_list, rownames(seob[[ASSAY]]))
if (length(missing_markers) > 0) {
  message("当前对象中缺少 marker：", paste(missing_markers, collapse = ", "))
}
marker_list <- intersect(marker_list, rownames(seob[[ASSAY]]))


# ============================================================
# 绘图
# ============================================================

p1 <- DimPlot(
  seob,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE
) +
  ggtitle(paste0(sample, " | resolution = ", resolution_value))

p2 <- DotPlot(
  seob,
  assay = ASSAY,
  features = marker_list,
  group.by = "seurat_clusters"
) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

p3 <- wrap_elements(tableGrob(marker_table, rows = NULL))
p2

p1 / p2 / p3
