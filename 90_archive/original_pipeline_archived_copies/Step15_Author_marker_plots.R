# ============================================================
# Step 15.2：批量保存最终手动注释
#
# 11 个组织或时期的 resolution 和 cluster 注释均已确定。
# 本脚本按 samples 的顺序逐个处理，并保存：
# 1. 每个组织或时期的 p1 到 p5、CSV 和 Seurat 对象
# 2. 包含全部11个注释对象的 annotated_list.rds
# 3. 全部 cluster 注释及重复细胞数量的合并 CSV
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
# 各组织/时期的手动注释
#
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
  # Flag_Leaf：依据 resolution = 0.15 的 DotPlot 初步注释；6、7 待复核。
  Flag_Leaf = c(
    "0" = "Mesophyll",
    "1" = "Mesophyll",
    "2" = "Epidermis",
    "3" = "Guard cell",
    "4" = "Vascular",
    "5" = "Fiber",
    "6" = "Low_Vascular",
    "7" = "Low_Epidermis"
  ),
  # Leaf：依据 resolution = 0.15 的 DotPlot 初步注释；4、6 待复核。
  Leaf = c(
    "0" = "Mesophyll",
    "1" = "Guard cell",
    "2" = "Mesophyll",
    "3" = "Mesophyll",
    "4" = "Low_Epidermis_or_Vascular",
    "5" = "Fiber",
    "6" = "Low_Mesophyll",
    "7" = "Parenchyma cell"
  ),
  # Root：依据 resolution = 0.15 的 DotPlot 初步注释；0、3、8 待复核。
  Root = c(
    "0" = "Low_Epidermis",
    "1" = "Cortex",
    "2" = "Meristem",
    "3" = "Low_Exodermis",
    "4" = "Epidermis near root hair",
    "5" = "Vascular",
    "6" = "Endodermis",
    "7" = "Epidermis",
    "8" = "Low_Vascular"
  ),
  # SAM：依据 resolution = 0.20 的 DotPlot 初步注释；cluster 8 待复核。
  SAM = c(
    "0" = "Parenchyma cell",
    "1" = "Leaf primordia apex",
    "2" = "Meristem",
    "3" = "Vascular",
    "4" = "Meristem",
    "5" = "Guard cell",
    "6" = "Epidermis",
    "7" = "Vascular",
    "8" = "Low_Proliferating cell"
  ),
  # Tiller_Bud：依据 resolution = 0.20 的 DotPlot 初步注释；1、2、8 待复核。
  Tiller_Bud = c(
    "0" = "Parenchyma cell",
    "1" = "Low_Epidermis_or_Meristem",
    "2" = "Low_Collenchyma",
    "3" = "Bud primordium",
    "4" = "Shoot apical meristem",
    "5" = "Vascular",
    "6" = "Bud axis",
    "7" = "Parenchyma cell",
    "8" = "Low_Vascular"
  ),
  # SP：依据 resolution = 0.25 的 DotPlot 初步注释；cluster 9、10 待复核。
  SP = c(
    "0" = "Ovule",
    "1" = "Pollen mother cell",
    "2" = "Tapetum",
    "3" = "Lodicule",
    "4" = "Epidermis",
    "5" = "Filament",
    "6" = "Stigma",
    "7" = "Ovary wall",
    "8" = "Vascular",
    "9" = "Low_Pollen mother cell",
    "10" = "Low_Unresolved"
  ),
  # Spikelet：对应作者的 Seed marker；依据 resolution = 0.15 的 DotPlot 注释。
  Spikelet = c(
    "0" = "Plumule",
    "1" = "Scutellum",
    "2" = "Low_Scutellum",
    "3" = "Epidermis",
    "4" = "Scutellum",
    "5" = "Vascular"
  ),
  # Spikelet_s3：对应作者的 Panicle (SP3) marker；cluster 3–6 待复核。
  Spikelet_s3 = c(
    "0" = "Palea",
    "1" = "Floret meristem",
    "2" = "Epidermis",
    "3" = "Low_Floret meristem",
    "4" = "Low_Epidermis_or_Floret meristem",
    "5" = "Low_Floret meristem",
    "6" = "Low_Floret meristem"
  ),
  # Spikelet_s4：对应作者的 Panicle (SP4) marker；cluster 3–5 待复核。
  Spikelet_s4 = c(
    "0" = "Palea",
    "1" = "Floret meristem",
    "2" = "Epidermis",
    "3" = "Low_Floret meristem",
    "4" = "Low_Epidermis",
    "5" = "Low_Floret meristem"
  ),
  # Spikelet_s6：对应作者的 Panicle (SP6) marker；cluster 3、4、8 待复核。
  Spikelet_s6 = c(
    "0" = "Ovule",
    "1" = "Stigma",
    "2" = "Ovule",
    "3" = "Low_Stigma_or_Tapetum",
    "4" = "Low_Pollen mother cell_or_Vascular",
    "5" = "Vascular",
    "6" = "Ovule",
    "7" = "Pollen mother cell",
    "8" = "Low_Ovule"
  )
)


# ============================================================
# Step 15.2.1：读取对象
# ============================================================

group_list <- readRDS(INPUT_RDS)
author_markers <- readRDS(MARKER_RDS)

missing_objects <- setdiff(samples, names(group_list))
missing_resolutions <- setdiff(samples, names(resolution))
missing_marker_groups <- setdiff(
  samples,
  names(author_markers$markers_by_group)
)
missing_annotations <- samples[
  vapply(
    cluster2type_by_group[samples],
    is.null,
    FUN.VALUE = logical(1)
  )
]

if (length(missing_objects) > 0L) {
  stop("group_list 缺少：", paste(missing_objects, collapse = ", "))
}

if (length(missing_resolutions) > 0L) {
  stop("resolution 缺少：", paste(missing_resolutions, collapse = ", "))
}

if (length(missing_marker_groups) > 0L) {
  stop(
    "作者 marker 缺少：",
    paste(missing_marker_groups, collapse = ", ")
  )
}

if (length(missing_annotations) > 0L) {
  stop(
    "cluster2type_by_group 尚未填写：",
    paste(missing_annotations, collapse = ", ")
  )
}

annotated_list <- list()
annotation_tables <- list()
replicate_tables <- list()


# ============================================================
# Step 15.2.2：循环处理全部11个组织或时期
# ============================================================

for (sample in samples) {
  cat(
    "\n============================================================",
    "\nStep 15.2 | ", sample,
    "\n============================================================\n",
    sep = ""
  )

  seob <- group_list[[sample]]

  if (!"RNA" %in% Assays(seob)) {
    stop("Step 15.2 | ", sample, " | 缺少 RNA assay")
  }

  if (!"sample" %in% colnames(seob[[]])) {
    stop("Step 15.2 | ", sample, " | metadata 缺少 sample 列")
  }

  if (!"umap" %in% Reductions(seob)) {
    stop("Step 15.2 | ", sample, " | 缺少 umap 降维结果")
  }

  DefaultAssay(seob) <- "RNA"

  sample_dir <- file.path(OUT_DIR, sample)
  dir.create(sample_dir, recursive = TRUE, showWarnings = FALSE)


  # ============================================================
  # Step 15.2.2.1：读取选定 resolution 的 cluster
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
  # Step 15.2.2.2：提取当前对象的作者 marker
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
  # Step 15.2.2.3：生成注释证据图 p1、p2、p3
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


  # ============================================================
  # Step 15.2.2.4：读取并检查当前对象的 cluster 注释
  # ============================================================

  cluster2type <- cluster2type_by_group[[sample]]

  if (
    is.null(names(cluster2type)) ||
      any(names(cluster2type) == "") ||
      anyDuplicated(names(cluster2type))
  ) {
    stop(sample, " 的 cluster2type 名称缺失或重复")
  }

  if (anyNA(cluster2type) || any(trimws(cluster2type) == "")) {
    stop(sample, " 的 cluster2type 中存在空注释")
  }

  unmapped_clusters <- setdiff(
    unique(clusters),
    names(cluster2type)
  )

  extra_clusters <- setdiff(
    names(cluster2type),
    unique(clusters)
  )

  if (length(unmapped_clusters) > 0L) {
    stop(
      sample, " 的以下 cluster 尚未注释：",
      paste(unmapped_clusters, collapse = ", ")
    )
  }

  if (length(extra_clusters) > 0L) {
    stop(
      sample, " 的 cluster2type 包含对象中不存在的 cluster：",
      paste(extra_clusters, collapse = ", ")
    )
  }


  # ============================================================
  # Step 15.2.2.5：把 cell_type 写入 metadata
  # ============================================================

  cell_type <- unname(cluster2type[clusters])
  names(cell_type) <- colnames(seob)

  seob$cell_type <- cell_type
  seob$annotation_resolution <- resolution_value

  if (anyNA(seob$cell_type)) {
    stop(sample, " 的 cell_type 中出现 NA")
  }

  Idents(seob) <- "cell_type"


  # ============================================================
  # Step 15.2.2.6：生成注释结果图 p4、p5
  # ============================================================

  p4 <- DimPlot(
    seob,
    reduction = "umap",
    group.by = "cell_type",
    label = TRUE,
    repel = TRUE
  ) +
    ggtitle("p4 | Cell-type UMAP")

  p5 <- DimPlot(
    seob,
    reduction = "umap",
    group.by = "cell_type",
    split.by = "sample",
    label = TRUE,
    repel = TRUE,
    ncol = 2
  )


  # ============================================================
  # Step 15.2.2.7：将 p1 到 p5 保存到同一个 PDF
  #
  # 第一行：p1 cluster UMAP + p4 cell-type UMAP
  # 第二行：各 cluster 的细胞数量
  # 第三行：p2 DotPlot
  # 第四行：p3 marker 表
  # 第五行：p5 按 Rep1、Rep2 分开的 UMAP
  # ============================================================

  p_all <- (
    (p1 | p4) /
      p_counts /
      p2 /
      p3 /
      p5
  ) +
    plot_layout(
      heights = c(2.2, 0.5, 3.5, 1.6, 2.8)
    ) +
    plot_annotation(
      title = paste0(sample, " | manual cell-type annotation"),
      subtitle = paste0("resolution = ", resolution_value)
    )

  ggsave(
    filename = file.path(
      sample_dir,
      paste0(sample, "_p1_to_p5_annotation.pdf")
    ),
    plot = p_all,
    width = 18,
    height = 27,
    units = "in",
    limitsize = FALSE
  )


  # ============================================================
  # Step 15.2.2.8：保存注释表和 Rep1、Rep2 细胞数量
  # ============================================================

  annotation_table <- data.frame(
    analysis_group = sample,
    resolution = resolution_value,
    cluster = names(cluster2type),
    cell_type = unname(cluster2type),
    n_cells = as.integer(cluster_counts[names(cluster2type)]),
    row.names = NULL
  )

  replicate_table <- as.data.frame(
    table(
      sample = seob$sample,
      cell_type = seob$cell_type
    )
  )

  replicate_table <- replicate_table[
    replicate_table$Freq > 0,
  ]

  colnames(replicate_table)[3] <- "n_cells"
  replicate_table$analysis_group <- sample
  replicate_table$resolution <- resolution_value

  write.csv(
    annotation_table,
    file = file.path(
      sample_dir,
      paste0(sample, "_cluster_annotation.csv")
    ),
    row.names = FALSE
  )

  write.csv(
    replicate_table,
    file = file.path(
      sample_dir,
      paste0(sample, "_cell_type_by_replicate.csv")
    ),
    row.names = FALSE
  )

  saveRDS(
    seob,
    file = file.path(
      sample_dir,
      paste0(sample, "_annotated.rds")
    )
  )


  # 把当前结果加入最终列表和合并表。
  annotated_list[[sample]] <- seob
  annotation_tables[[sample]] <- annotation_table
  replicate_tables[[sample]] <- replicate_table

  print(annotation_table)

  cat(
    "\n注释完成：", sample,
    "\n结果目录：", sample_dir,
    "\n"
  )
}


# ============================================================
# Step 15.2.3：检查并保存全部最终注释
# ============================================================

if (!identical(names(annotated_list), samples)) {
  stop("annotated_list 未按 samples 顺序包含全部11个对象")
}

annotation_complete <- vapply(
  annotated_list,
  function(obj) {
    "cell_type" %in% colnames(obj[[]]) &&
      !anyNA(obj$cell_type)
  },
  FUN.VALUE = logical(1)
)

if (!all(annotation_complete)) {
  stop(
    "以下对象的最终注释不完整：",
    paste(names(annotation_complete)[!annotation_complete], collapse = ", ")
  )
}

all_annotation_table <- do.call(
  rbind,
  annotation_tables[samples]
)
row.names(all_annotation_table) <- NULL

all_replicate_table <- do.call(
  rbind,
  replicate_tables[samples]
)
row.names(all_replicate_table) <- NULL

progress_table <- data.frame(
  sample = samples,
  resolution = unname(resolution[samples]),
  n_cells = vapply(
    annotated_list,
    function(obj) as.integer(ncol(obj)),
    FUN.VALUE = integer(1)
  ),
  status = "annotated",
  row.names = NULL
)

write.csv(
  all_annotation_table,
  file.path(OUT_DIR, "all_cluster_annotations.csv"),
  row.names = FALSE
)

write.csv(
  all_replicate_table,
  file.path(OUT_DIR, "all_cell_type_by_replicate.csv"),
  row.names = FALSE
)

write.csv(
  progress_table,
  file.path(OUT_DIR, "annotation_progress.csv"),
  row.names = FALSE
)

save_final_rds <- function(object, filename) {
  temporary_rds <- tempfile(
    pattern = "final_annotation_",
    tmpdir = dirname(filename)
  )

  saveRDS(object, temporary_rds)

  if (!file.rename(temporary_rds, filename)) {
    stop("最终 RDS 保存失败；临时文件位于：", temporary_rds)
  }
}

annotated_rds <- file.path(OUT_DIR, "annotated_list.rds")

save_final_rds(annotated_list, annotated_rds)

print(progress_table)

cat(
  "\n全部11个组织或时期注释完成。",
  "\n最终列表：", annotated_rds,
  "\ncluster 汇总：", file.path(OUT_DIR, "all_cluster_annotations.csv"),
  "\n重复汇总：", file.path(OUT_DIR, "all_cell_type_by_replicate.csv"),
  "\n"
)

# 下次开展下游分析时，可单独运行：
# annotated_list <- readRDS(file.path(OUT_DIR, "annotated_list.rds"))
# names(annotated_list)
# seob <- annotated_list[["Culm"]]
