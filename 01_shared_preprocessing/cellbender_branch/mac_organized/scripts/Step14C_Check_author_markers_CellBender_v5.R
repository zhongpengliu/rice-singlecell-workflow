# ============================================================
# Step 14C：CellBender版，检查各器官/时期的作者 marker 是否存在
# 输入：CellBender版Step14 的 group_list、Step15.1整理的author_markers
# 检查 RNA counts 和 SCT data；不修改对象，也不重新标准化。
# ============================================================

rm(list = ls())
library(Seurat)

# Step 14C.1：读取对象和作者 marker，设置输出目录
ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"

group_list <- readRDS(file.path(
  ROOT, "results/analysis_2026/step14_merge_replicates_cellbender/all_tissues_resolution_candidates.rds"
))
author_markers <- readRDS(file.path(
  ROOT, "results/step15_author_markers/author_markers.rds"
))

OUT_DIR <- file.path(ROOT, "results/analysis_2026/step14C_marker_check_cellbender")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

marker_table <- author_markers$marker_table
groups <- names(group_list)
if (length(groups) == 0) stop("group_list 中没有命名的对象")
if (is.null(marker_table)) stop("author_markers 中没有 marker_table")

check_tables <- list()
summary_tables <- list()

# Step 14C.2：每次检查一个器官/时期
for (group in groups) {
  cat("\n========== Step 14C |", group, "==========\n")
  obj <- group_list[[group]]

  # 例如 group = "Culm"，只提取 Culm 对应的作者 marker。
  current <- marker_table[
    marker_table$analysis_group == group,
    c("analysis_group", "celltype", "gene_seurat"), drop = FALSE
  ]
  names(current) <- c("analysis_group", "cell_type", "marker")
  if (nrow(current) == 0) stop(group, " 没有对应的作者 marker")

  # 新 Step14 已将 RNA counts 合并为一个 layer。
  if (!all(c("RNA", "SCT") %in% Assays(obj))) stop(group, " 缺少 RNA 或 SCT assay")
  if (!"counts" %in% Layers(obj[["RNA"]])) stop(group, " 没有合并后的 RNA counts")
  if (!"data" %in% Layers(obj[["SCT"]])) stop(group, " 没有 SCT data")

  RNA_counts <- LayerData(obj, assay = "RNA", layer = "counts")
  SCT_genes <- rownames(LayerData(obj, assay = "SCT", layer = "data"))

  # TRUE = 基因在这个表达矩阵中；FALSE = 矩阵中没有这个基因。
  current$in_RNA <- current$marker %in% rownames(RNA_counts)
  current$in_SCT <- current$marker %in% SCT_genes

  # Step 14C.3：统计CellBender RNA counts的阳性细胞数和总UMI
  # 缺失基因填 NA；存在但完全不表达的基因填 0。
  current$positive_cells <- NA_real_
  current$total_UMI <- NA_real_
  present_rows <- which(current$in_RNA)

  if (length(present_rows) > 0) {
    marker_counts <- RNA_counts[current$marker[present_rows], , drop = FALSE]
    current$positive_cells[present_rows] <- as.numeric(Matrix::rowSums(marker_counts > 0))
    current$total_UMI[present_rows] <- as.numeric(Matrix::rowSums(marker_counts))
  }

  current$status <- "RNA 和 SCT 均存在"
  current$status[!current$in_SCT] <- "RNA 存在，SCT 缺失"
  zero_rows <- which(current$in_RNA & current$positive_cells == 0)
  current$status[zero_rows] <- "RNA 存在，但 counts 全为 0"
  current$status[!current$in_RNA] <- "RNA 缺失"

  print(current, row.names = FALSE)
  write.csv(current, file.path(OUT_DIR, paste0(group, "_marker_check.csv")), row.names = FALSE)
  check_tables[[group]] <- current

  # 每个器官的汇总按不同基因计数，同一基因只计一次。
  unique_markers <- current[!duplicated(current$marker), ]
  summary_tables[[group]] <- data.frame(
    analysis_group = group,
    n_markers = nrow(unique_markers),
    RNA_present = sum(unique_markers$in_RNA),
    RNA_missing = sum(!unique_markers$in_RNA),
    SCT_present = sum(unique_markers$in_SCT),
    SCT_missing = sum(!unique_markers$in_SCT),
    RNA_zero_expression = sum(unique_markers$positive_cells == 0, na.rm = TRUE)
  )
}

# Step 14C.4：保存所有器官的明细、汇总和缺失 marker 表
all_checks <- do.call(rbind, check_tables)
summary_table <- do.call(rbind, summary_tables)
row.names(all_checks) <- NULL
row.names(summary_table) <- NULL

missing_markers <- all_checks[!all_checks$in_RNA | !all_checks$in_SCT, ]

write.csv(all_checks, file.path(OUT_DIR, "all_markers_check.csv"), row.names = FALSE)
write.csv(summary_table, file.path(OUT_DIR, "marker_check_summary.csv"), row.names = FALSE)
write.csv(missing_markers, file.path(OUT_DIR, "missing_markers.csv"), row.names = FALSE)

print(summary_table, row.names = FALSE)
cat("\nFinished:", OUT_DIR, "\n")
