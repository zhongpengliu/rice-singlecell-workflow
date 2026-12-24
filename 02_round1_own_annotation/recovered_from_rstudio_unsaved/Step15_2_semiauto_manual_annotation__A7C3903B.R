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

sample <- samples[2]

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


# ============================================================
# Step 15.2.5：读取并检查当前对象的 cluster 注释
# ============================================================

cluster2type <- cluster2type_by_group[[sample]]

if (is.null(cluster2type)) {
  # 尚未填写 cluster2type 时，先保存 p1、p2、p3 供人工判断。
  p_preview <- (
    p1 /
      p_counts /
      p2 /
      p3
  ) +
    plot_layout(heights = c(2, 0.5, 4, 2)) +
    plot_annotation(
      title = paste0(sample, " | marker evidence"),
      subtitle = paste0("resolution = ", resolution_value)
    )
  
  preview_file <- file.path(
    sample_dir,
    paste0(sample, "_marker_evidence.pdf")
  )
  
  ggsave(
    filename = preview_file,
    plot = p_preview,
    width = 16,
    height = 19,
    units = "in",
    limitsize = FALSE
  )
  
  cat(
    "\n", sample, " 尚未填写 cluster2type。",
    "\n请查看：", preview_file,
    "\n填写 cluster2type_by_group 后再次运行。\n"
  )
  
} else {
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
      "以下 cluster 尚未注释：",
      paste(unmapped_clusters, collapse = ", ")
    )
  }
  
  if (length(extra_clusters) > 0L) {
    stop(
      "cluster2type 包含对象中不存在的 cluster：",
      paste(extra_clusters, collapse = ", ")
    )
  }
  
  
  # ============================================================
  # Step 15.2.6：把 cell_type 写入 metadata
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
  # Step 15.2.7：生成注释结果图 p4、p5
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
  # Step 15.2.8：将 p1 到 p5 保存到同一个 PDF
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
  # Step 15.2.9：保存注释表和 Rep1、Rep2 细胞数量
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
  
  
  # ============================================================
  # Step 15.2.10：将当前注释对象加入 annotated_list，供下游分析
  #
  # 每次重新运行脚本时先读取旧进度，再更新当前对象，
  # 因此切换 samples[数字] 不会丢失之前完成的注释。
  # 同一个组织再次注释时，只更新列表中该组织的对象。
  # annotated_list 只包含已完成注释的对象，不需要等 11 个全部完成。
  # ============================================================
  
  annotated_rds <- file.path(
    OUT_DIR,
    "annotated_list.rds"
  )
  
  # 兼容旧脚本保存的进度；以后统一读写 annotated_list.rds。
  legacy_progress_rds <- file.path(
    OUT_DIR,
    "annotation_progress.rds"
  )
  
  if (file.exists(annotated_rds)) {
    annotated_list <- readRDS(annotated_rds)
  } else if (file.exists(legacy_progress_rds)) {
    annotated_list <- readRDS(legacy_progress_rds)
  } else {
    annotated_list <- list()
  }
  
  # 例如：annotated_list[["Culm"]] <- seob
  annotated_list[[sample]] <- seob
  
  # 已完成对象按 samples 的顺序排列，未完成对象暂不加入。
  annotated_list <- annotated_list[
    order(match(names(annotated_list), samples))
  ]
  
  # 先写完临时文件，再替换正式文件，避免保存中断破坏旧列表。
  temporary_rds <- tempfile(pattern = "annotated_list_", tmpdir = OUT_DIR)
  saveRDS(annotated_list, temporary_rds)
  if (!file.rename(temporary_rds, annotated_rds)) {
    stop("注释列表已写入临时文件，但更新失败：", temporary_rds)
  }
  
  progress_table <- data.frame(
    sample = samples,
    resolution = unname(resolution[samples]),
    status = ifelse(
      samples %in% names(annotated_list),
      "annotated",
      "pending"
    ),
    row.names = NULL
  )
  
  write.csv(
    progress_table,
    file = file.path(OUT_DIR, "annotation_progress.csv"),
    row.names = FALSE
  )
  
  # 11 个对象全部完成后，额外保存最终对象列表。
  if (all(samples %in% names(annotated_list))) {
    annotation_complete <- vapply(
      samples,
      function(x) {
        "cell_type" %in% colnames(annotated_list[[x]][[]])
      },
      FUN.VALUE = logical(1)
    )
    
    if (all(annotation_complete)) {
      saveRDS(
        annotated_list[samples],
        file.path(OUT_DIR, "all_tissues_annotated.rds")
      )
    }
  }
  
  print(annotation_table)
  print(progress_table)
  print(names(annotated_list))
  
  cat(
    "\n注释完成：", sample,
    "\n结果目录：", sample_dir,
    "\n下游分析列表：", annotated_rds,
    "\n"
  )
}

# 下次开展下游分析时，可单独运行：
# annotated_list <- readRDS(file.path(OUT_DIR, "annotated_list.rds"))
# names(annotated_list)
# seob <- annotated_list[["Culm"]]