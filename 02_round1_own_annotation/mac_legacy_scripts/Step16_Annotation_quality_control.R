# ============================================================
# Step 16：注释质量检查
#
# 输入：
# 1. Step 15 完成注释的 annotated_list.rds
# 2. Step 15.1 整理的作者 marker
#
# 检查：
# 1. 作者 marker 是否仍存在于 RNA assay
# 2. 每种细胞类型在 Rep1、Rep2 中的细胞数和比例
# 3. 哪些细胞类型只出现在一个重复中
# 4. 哪些注释带有 Low_ 前缀
#
# 本脚本只检查，不修改 annotated_list。
# ============================================================

rm(list = ls())

library(Seurat)
library(ggplot2)
library(patchwork)


# ============================================================
# 路径
# ============================================================

ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"

ANNOTATED_RDS <- file.path(
  ROOT,
  "results/step15_manual_annotation/annotated_list.rds"
)

MARKER_RDS <- file.path(
  ROOT,
  "results/step15_author_markers/author_markers.rds"
)

OUT_DIR <- file.path(
  ROOT,
  "results/step16_annotation_QC"
)

dir.create(
  OUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 读取数据
# ============================================================

annotated_list <- readRDS(ANNOTATED_RDS)
author_markers <- readRDS(MARKER_RDS)

groups <- names(annotated_list)

if (is.null(groups) || any(groups == "")) {
  stop("annotated_list 中的对象必须带有组织或时期名称")
}

cat("需要检查的对象：\n")
print(groups)


# ============================================================
# 创建空列表，用于收集11个对象的检查结果
# ============================================================

marker_results <- list()
celltype_results <- list()
low_results <- list()
summary_results <- list()
proportion_plots <- list()


# ============================================================
# 逐个检查11个组织或时期
# ============================================================

for (group in groups) {

  cat(
    "\n============================================================",
    "\nStep 16 | ", group,
    "\n============================================================\n",
    sep = ""
  )

  obj <- annotated_list[[group]]

  if (!"RNA" %in% Assays(obj)) {
    stop(group, " 缺少 RNA assay")
  }

  if (!all(c("sample", "seurat_clusters", "cell_type") %in%
           colnames(obj[[]]))) {
    stop(group, " 缺少 sample、seurat_clusters 或 cell_type")
  }

  sample_names <- sort(unique(as.character(obj$sample)))

  if (length(sample_names) != 2L) {
    stop(group, " 应该正好包含 Rep1、Rep2 两个样本")
  }


  # ----------------------------------------------------------
  # 检查 1：作者 marker 是否存在
  # ----------------------------------------------------------

  marker_table <- author_markers$marker_table[
    author_markers$marker_table$analysis_group == group,
  ]

  marker_table$present_in_RNA <-
    marker_table$gene_seurat %in% rownames(obj[["RNA"]])

  marker_results[[group]] <- marker_table

  cat(
    "作者 marker：", nrow(marker_table),
    " | 缺失：", sum(!marker_table$present_in_RNA),
    "\n",
    sep = ""
  )


  # ----------------------------------------------------------
  # 检查 2：Rep1、Rep2 中每种细胞类型的数量和比例
  # ----------------------------------------------------------

  celltype_table <- as.data.frame(
    table(
      sample = as.character(obj$sample),
      cell_type = as.character(obj$cell_type)
    )
  )

  colnames(celltype_table)[3] <- "n_cells"

  sample_totals <- tapply(
    obj$cell_type,
    obj$sample,
    length
  )

  celltype_table$percent <- round(
    100 * celltype_table$n_cells /
      sample_totals[as.character(celltype_table$sample)],
    2
  )

  celltype_table$analysis_group <- group

  celltype_table <- celltype_table[, c(
    "analysis_group",
    "sample",
    "cell_type",
    "n_cells",
    "percent"
  )]

  celltype_results[[group]] <- celltype_table


  # ----------------------------------------------------------
  # 检查 3：统计只出现在一个重复中的细胞类型
  # ----------------------------------------------------------

  presence_matrix <- xtabs(
    n_cells ~ cell_type + sample,
    data = celltype_table
  )

  missing_in_one_replicate <- sum(
    rowSums(presence_matrix > 0) < 2
  )


  # ----------------------------------------------------------
  # 检查 4：提取带 Low_ 前缀的 cluster
  # ----------------------------------------------------------

  cluster_table <- as.data.frame(
    table(
      cluster = as.character(obj$seurat_clusters),
      cell_type = as.character(obj$cell_type)
    )
  )

  colnames(cluster_table)[3] <- "n_cells"

  low_table <- cluster_table[
    cluster_table$n_cells > 0 &
      startsWith(as.character(cluster_table$cell_type), "Low_"),
  ]

  low_table$analysis_group <- group

  low_table <- low_table[, c(
    "analysis_group",
    "cluster",
    "cell_type",
    "n_cells"
  )]

  low_results[[group]] <- low_table

  low_cells <- sum(
    startsWith(as.character(obj$cell_type), "Low_")
  )


  # ----------------------------------------------------------
  # 当前组织或时期的汇总结果
  # ----------------------------------------------------------

  resolution_value <- unique(obj$annotation_resolution)

  if (length(resolution_value) != 1L) {
    stop(group, " 的 annotation_resolution 不唯一")
  }

  summary_results[[group]] <- data.frame(
    analysis_group = group,
    resolution = resolution_value,
    total_cells = ncol(obj),
    cell_types = length(unique(obj$cell_type)),
    author_markers = nrow(marker_table),
    missing_markers = sum(!marker_table$present_in_RNA),
    low_cells = low_cells,
    low_percent = round(100 * low_cells / ncol(obj), 2),
    cell_types_missing_in_one_replicate = missing_in_one_replicate,
    row.names = NULL
  )


  # ----------------------------------------------------------
  # 绘制 Rep1、Rep2 的细胞类型比例
  # ----------------------------------------------------------

  p <- ggplot(
    celltype_table,
    aes(
      x = cell_type,
      y = percent,
      fill = sample
    )
  ) +
    geom_col(
      position = "dodge",
      width = 0.8
    ) +
    coord_flip() +
    labs(
      title = group,
      x = NULL,
      y = "Cells (%)",
      fill = "Sample"
    ) +
    theme_bw(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold")
    )

  proportion_plots[[group]] <- p
}


# ============================================================
# 合并11个对象的结果
# ============================================================

all_marker_table <- do.call(
  rbind,
  marker_results
)
row.names(all_marker_table) <- NULL

missing_marker_table <- all_marker_table[
  !all_marker_table$present_in_RNA,
]

all_celltype_table <- do.call(
  rbind,
  celltype_results
)
row.names(all_celltype_table) <- NULL

all_low_table <- do.call(
  rbind,
  low_results
)
row.names(all_low_table) <- NULL

qc_summary <- do.call(
  rbind,
  summary_results
)
row.names(qc_summary) <- NULL


# ============================================================
# 保存 CSV
# ============================================================

write.csv(
  all_marker_table,
  file.path(OUT_DIR, "all_author_marker_presence.csv"),
  row.names = FALSE
)

write.csv(
  missing_marker_table,
  file.path(OUT_DIR, "missing_author_markers.csv"),
  row.names = FALSE
)

write.csv(
  all_celltype_table,
  file.path(OUT_DIR, "cell_type_by_replicate.csv"),
  row.names = FALSE
)

write.csv(
  all_low_table,
  file.path(OUT_DIR, "low_confidence_clusters.csv"),
  row.names = FALSE
)

write.csv(
  qc_summary,
  file.path(OUT_DIR, "annotation_QC_summary.csv"),
  row.names = FALSE
)


# ============================================================
# 保存所有组织或时期的比例总览 PDF
# ============================================================

all_proportion_plots <- wrap_plots(
  proportion_plots,
  ncol = 2
) +
  plot_annotation(
    title = "Cell-type proportions in Rep1 and Rep2"
  )

ggsave(
  filename = file.path(
    OUT_DIR,
    "all_groups_cell_type_proportions.pdf"
  ),
  plot = all_proportion_plots,
  width = 18,
  height = 28,
  units = "in",
  limitsize = FALSE
)


# ============================================================
# 打印结果
# ============================================================

print(qc_summary)

cat(
  "\nStep 16 finished。",
  "\n结果目录：", OUT_DIR,
  "\n首先查看：annotation_QC_summary.csv",
  "\n然后查看：missing_author_markers.csv",
  "\n以及：all_groups_cell_type_proportions.pdf",
  "\n",
  sep = ""
)
