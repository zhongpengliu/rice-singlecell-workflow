# ============================================================
# Step 15B：把看图确认后的 cluster -> celltype 写入对象
# 前提：已填写 Step 15 输出的 cluster_annotations_res_*.csv。
# marker 图不足以确定的 cluster 可填写 Unknown，保留到后续继续检查。
# ============================================================

library(Seurat)
library(ggplot2)
ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"
OUT_DIR <- file.path(ROOT, "results/step15_author_markers")
resolution <- readRDS(file.path(OUT_DIR, "annotation_resolutions.rds"))
groups <- names(resolution)
# 如果只完成一个组的注释，可以先运行：groups <- "Spikelet_s3"

for (group in groups) {
  cat("\nStep 15B |", group, "\n")
  res <- resolution[[group]]
  group_dir <- file.path(OUT_DIR, group)
  obj <- readRDS(file.path(group_dir, paste0("annotation_input_res_", res, ".rds")))
  labels <- read.csv(
    file.path(group_dir, paste0("cluster_annotations_res_", res, ".csv")),
    colClasses = "character", check.names = FALSE
  )
  if (!all(c("group", "resolution", "cluster", "celltype") %in% names(labels))) {
    stop(group, " 注释表缺少必需列")
  }
  labels$celltype <- trimws(labels$celltype)
  if (anyNA(labels[, c("group", "resolution", "cluster", "celltype")]) ||
      any(labels$celltype == "") || anyDuplicated(labels$cluster) ||
      !all(labels$group == group) || !all(labels$resolution == as.character(res)) ||
      !setequal(labels$cluster, unique(obj$annotation_cluster))) {
    stop(group, "：请检查注释表的组名、resolution 和 cluster，并填完 celltype")
  }
  obj$celltype <- labels$celltype[match(obj$annotation_cluster, labels$cluster)]
  Idents(obj) <- "celltype"
  saveRDS(obj, file.path(group_dir, paste0(group, "_annotated_res_", res, ".rds")))
  write.csv(obj[[]], file.path(group_dir, paste0("cell_metadata_res_", res, ".csv")))
  write.csv(as.data.frame(table(sample = obj$sample, celltype = obj$celltype)),
            file.path(group_dir, paste0("celltype_counts_res_", res, ".csv")), row.names = FALSE)
  ggsave(file.path(group_dir, paste0("UMAP_celltype_res_", res, ".pdf")),
         DimPlot(obj, group.by = "celltype", label = TRUE), width = 10, height = 8)
}
