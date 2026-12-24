# ============================================================
# Step 15.2：使用作者 marker 半自动手动注释
#
# 每次只处理一个组织或时期：
# 1. 修改 sample <- samples[数字]
# 2. 查看 p1、p2、p3
# 3. 在 cluster2type_by_group 中填写该对象的 cluster 注释
# 4. 再次运行，自动生成 p1 到 p5、表格和注释对象
# 5. 每次完成后，当前对象加入 annotated_list 并保存为 annotated_list.rds
#
# p1：按 cluster 显示的 UMAP
# p2：作者 marker DotPlot
# p3：作者 marker 对照表
# p4：按 cell_type 显示的 UMAP
# p5：按 Rep1、Rep2 分开的 cell_type UMAP
# PDF 中还会显示所选 resolution 下每个 cluster 的细胞数量。
# ============================================================

rm(list = ls())

library(Seurat)
library(ggplot2)
library(gridExtra)
library(patchwork)


# ============================================================
# 路径
# ============================================================

ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"

INPUT_RDS <- file.path(
  ROOT,
  "results/step14_merge_replicates/all_tissues_resolution_candidates.rds"
)

MARKER_RDS <- file.path(
  ROOT,
  "results/step15_author_markers/author_markers.rds"
)

OUT_DIR <- file.path(
  ROOT,
  "results/step15_manual_annotation"
)

dir.create(
  OUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 11 个组织/时期及其最终 resolution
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
  Leaf = 0.15,
  Root = 0.15,
  SAM = 0.20,
  Tiller_Bud = 0.20,
  SP = 0.25,
  Spikelet = 0.15,
  Spikelet_s3 = 0.20,
  Spikelet_s4 = 0.20,
  Spikelet_s6 = 0.10
)


# ============================================================
# 手动选择本次需要处理的对象
#
# samples[1]  = Culm
# samples[2]  = Flag_Leaf
# samples[3]  = Leaf
# samples[4]  = Root
# samples[5]  = SAM
# samples[6]  = Tiller_Bud
# samples[7]  = SP
# samples[8]  = Spikelet
# samples[9]  = Spikelet_s3
# samples[10] = Spikelet_s4
# samples[11] = Spikelet_s6
# ============================================================

sample <- samples[6]

if (length(sample) != 1L || is.na(sample)) {
  stop("samples[数字] 超出范围，请选择 1 到 11")
}


# ============================================================
# 各组织/时期的手动注释
#
# 已经确认的对象填写 c("cluster" = "cell_type", ...)。
# 尚未注释的对象暂时保留 NULL。
# 多个 cluster 可以对应同一种 cell_type。
# 低置信度注释使用 Low_ 前缀。
# ============================================================

cluster2type_by_group <- list(
  Culm = c(
    "0" = "Procambium",
    "1" = "Low_Parenchyma cell",
    "2" = "Low_Procambium",
    "3" = "Vascular",
    "4" = "Epidermis",
    "5" = "Vascular",
    "6" = "Cortex",
    "7" = "Collenchyma",
    "8" = "Low_Vascular"
  ),
  Flag_Leaf = NULL,
  Leaf = NULL,
  Root = NULL,
  SAM = NULL,
  Tiller_Bud = NULL,
  SP = NULL,
  Spikelet = NULL,
  Spikelet_s3 = NULL,
  Spikelet_s4 = NULL,
  Spikelet_s6 = NULL
)


# ============================================================
# Step 15.2.1：读取对象
# ============================================================

group_list <- readRDS(INPUT_RDS)
author_markers <- readRDS(MARKER_RDS)

if (!sample %in% names(group_list)) {
  stop(sample, " 不在 group_list 中")
}

if (!sample %in% names(resolution)) {
  stop(sample, " 没有设置 resolution")
}

if (!sample %in% names(author_markers$markers_by_group)) {
  stop(sample, " 没有作者 marker")
}

seob <- group_list[[sample]]
DefaultAssay(seob) <- "RNA"

sample_dir <- file.path(OUT_DIR, sample)
dir.create(sample_dir, recursive = TRUE, showWarnings = FALSE)


# ============================================================
# Step 15.2.2：读取选定 resolution 的 cluster
# ============================================================

resolution_value <- resolution[[sample]]
cluster_column <- paste0("RNA_snn_res.", resolution_value)

if (!cluster_column %in% colnames(seob[[]])) {
  available_columns <- grep(
    "^RNA_snn_res\\.",
    colnames(seob[[]]),
    value = TRUE
  )
  
  stop(
    "找不到 ", cluster_column,
    "；当前存在：",
    paste(available_columns, collapse = ", ")
  )
}

seob$seurat_clusters <- seob[[cluster_column, drop = TRUE]]
Idents(seob) <- "seurat_clusters"

clusters <- as.character(seob$seurat_clusters)

cat(
  "\n当前对象：", sample,
  "\nresolution：", resolution_value,
  "\ncluster 列：", cluster_column,
  "\n"
)

# 按本次选择的 resolution 统计，各 cluster 的数量不会因注释合并而改变。
cluster_counts <- table(seob$seurat_clusters)
print(cluster_counts)


# ============================================================
# Step 15.2.3：提取当前对象的作者 marker
# ============================================================

marker_by_celltype <- author_markers$markers_by_group[[sample]]

if (is.null(marker_by_celltype) || length(marker_by_celltype) == 0L) {
  stop(sample, " 的作者 marker 为空")
}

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

marker_list <- unique(
  unlist(marker_by_celltype, use.names = FALSE)
)

missing_markers <- setdiff(
  marker_list,
  rownames(seob[["RNA"]])
)

if (length(missing_markers) > 0L) {
  message(
    "当前对象中缺少 marker：",
    paste(missing_markers, collapse = ", ")
  )
}

marker_list <- intersect(
  marker_list,
  rownames(seob[["RNA"]])
)

if (length(marker_list) == 0L) {
  stop(sample, " 中没有可用于绘图的作者 marker")
}



# ============================================================
# Step 15.2.4：生成注释证据图 p1、p2、p3
# ============================================================

p1 <- DimPlot(
  seob,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE
) +
  ggtitle("p1 | Cluster UMAP")

p2 <- DotPlot(
  seob,
  assay = "RNA",
  features = marker_list,
  group.by = "seurat_clusters"
) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  ) +
  labs(
    title = "p2 | Author marker DotPlot",
    x = "Author marker",
    y = "Cluster"
  )

p3 <- wrap_elements(
  tableGrob(
    marker_table,
    rows = NULL
  )
)

# 横向两行表：第一行是 cluster 编号，第二行是对应的细胞数量。
cluster_count_table <- rbind(
  Cluster = names(cluster_counts),
  Cells = as.integer(cluster_counts)
)

p_counts <- wrap_elements(
  tableGrob(
    cluster_count_table,
    cols = NULL,
    theme = ttheme_minimal(base_size = 12)
  )
) +
  ggtitle(paste0("Cells per cluster | Total = ", sum(cluster_counts)))

p1 / p2 / p3
