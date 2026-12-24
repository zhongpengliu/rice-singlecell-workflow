# ============================================================
# Step 15：CellBender版，根据作者marker自动生成候选注释
# 每次选择一个组织及其 resolution；结果还需要人工确认。
# 方法：marker在各cluster间的相对表达 × 表达比例，再对同类型marker取平均。
# ============================================================

rm(list = ls())
library(Seurat)
library(ggplot2)
library(patchwork)

# Step 15.1：读取CellBender版候选聚类对象和已整理的作者marker
ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"
group_list <- readRDS(file.path(
  ROOT, "results/analysis_2026/step14_merge_replicates_cellbender/all_tissues_resolution_candidates.rds"
))
author_markers <- readRDS(file.path(
  ROOT, "results/step15_author_markers/author_markers.rds"
))

# Step 15.2：每次只改这两个参数
samples <- names(group_list)
print(samples)
sample <- samples[1]  # 新Step14中：1=Culm，2=Flag_Leaf，3=Leaf，依此类推
RESOLUTION <- 0.15   # 填写本轮为当前组织选定的值
ASSAY <- "SCT"      # CellBender版Step14使用SCTransform

# 以下是候选提示规则，不是作者给定参数，也不是置信概率。
MIN_SCORE <- 0.10  # 分数低于此值，加Low_前缀
MIN_PCT <- 10      # marker平均表达比例低于10%，加Low_前缀
MIN_GAP <- 0.05    # 第一、第二候选分差小于此值，加Low_前缀

OUT_DIR <- file.path(
  ROOT, "results/analysis_2026/step15_candidate_annotation_cellbender",
  sample, paste0("res_", RESOLUTION)
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

seob <- group_list[[sample]]
cluster_column <- paste0("SCT_snn_res.", RESOLUTION)
if (!cluster_column %in% colnames(seob[[]])) stop("找不到聚类列：", cluster_column)
seob$seurat_clusters <- seob[[cluster_column, drop = TRUE]]
Idents(seob) <- "seurat_clusters"
DefaultAssay(seob) <- ASSAY
if (length(levels(Idents(seob))) < 2L) stop("相对表达评分需要至少两个cluster")

# Step 15.3：提取当前组织的作者 marker，记录缺失基因
marker_by_celltype <- author_markers$markers_by_group[[sample]]
if (is.null(marker_by_celltype)) stop(sample, " 没有对应的作者marker")
all_markers <- unique(unlist(marker_by_celltype, use.names = FALSE))
available_genes <- rownames(LayerData(seob, assay = ASSAY, layer = "data"))
missing_markers <- setdiff(all_markers, available_genes)
if (length(missing_markers) > 0) message("SCT中缺少marker：", paste(missing_markers, collapse = ", "))
write.csv(data.frame(gene = missing_markers),
          file.path(OUT_DIR, "missing_markers.csv"), row.names = FALSE)
marker_list <- intersect(all_markers, available_genes)
if (length(marker_list) == 0) stop("当前SCT中没有可用marker")

# Step 15.4：DotPlot自动计算平均表达、相对表达和表达比例
# avg.exp.scaled：同一基因在不同cluster之间的标准化平均表达。
# pct.exp：当前SCT data中，该基因表达值>0的细胞百分比。
p_marker <- DotPlot(
  seob, assay = ASSAY, features = marker_list, group.by = "seurat_clusters"
) + theme(axis.text.x = element_text(angle = 45, hjust = 1))

marker_stats <- p_marker$data
# 恒定表达基因可能产生NaN；将其相对表达分数设为0。
marker_stats$avg.exp.scaled[!is.finite(marker_stats$avg.exp.scaled)] <- 0
marker_stats$score <- pmax(marker_stats$avg.exp.scaled, 0) * marker_stats$pct.exp / 100

# Step 15.5：为每种细胞类型计算各cluster的分数
score_tables <- list()
for (cell_type in names(marker_by_celltype)) {
  genes <- marker_by_celltype[[cell_type]]
  d <- marker_stats[marker_stats$features.plot %in% genes, ]
  if (nrow(d) == 0) next  # 没有可用marker的类型不参与排名

  # 同类型多个marker取平均；每行对应一个cluster。
  type_scores <- aggregate(cbind(score, pct.exp) ~ id, data = d, FUN = mean)
  names(type_scores) <- c("cluster", "score", "pct_expressed")
  type_scores$cell_type <- cell_type
  type_scores$markers_used <- length(intersect(genes, marker_list))
  type_scores$markers_total <- length(genes)
  score_tables[[cell_type]] <- type_scores
}
scores <- do.call(rbind, score_tables)
row.names(scores) <- NULL

# Step 15.6：每个cluster取最高分候选，并标记证据不足的结果
candidate_tables <- list()
for (cluster in levels(Idents(seob))) {
  current <- scores[as.character(scores$cluster) == cluster, ]
  current <- current[order(current$score, decreasing = TRUE), ]
  best <- current[1, ]
  second_type <- if (nrow(current) >= 2) current$cell_type[2] else NA_character_
  gap <- if (nrow(current) >= 2) best$score - current$score[2] else NA_real_

  # 记录需要复核的原因。
  issues <- character()
  if (best$score < MIN_SCORE) issues <- c(issues, "分数低")
  if (best$pct_expressed < MIN_PCT) issues <- c(issues, "表达比例低")
  if (is.na(gap) || gap < MIN_GAP) issues <- c(issues, "缺少明确的候选分差")
  if (best$markers_used < best$markers_total) issues <- c(issues, "marker不完整")

  label <- best$cell_type
  if (length(issues) > 0) label <- paste0("Low_", label)
  if (best$score <= 0) {
    label <- "Unassigned"
    issues <- "没有正向相对表达支持"
  }

  candidate_tables[[cluster]] <- data.frame(
    sample = sample, resolution = RESOLUTION, cluster = cluster,
    n_cells = sum(as.character(seob$seurat_clusters) == cluster),
    candidate_type = label, top_type = best$cell_type,
    second_type = second_type, score = best$score, score_gap = gap,
    pct_expressed = best$pct_expressed,
    markers_used = best$markers_used, markers_total = best$markers_total,
    review_note = if (length(issues) > 0) paste(issues, collapse = "; ") else "规则支持，仍需人工确认"
  )
}
candidate_table <- do.call(rbind, candidate_tables)
row.names(candidate_table) <- NULL

# Step 15.7：将候选标签加入当前对象，用unname避免metadata名称匹配错误
labels <- candidate_table$candidate_type[
  match(as.character(seob$seurat_clusters), candidate_table$cluster)
]
seob$candidate_type <- unname(labels)

p_clusters <- DimPlot(seob, group.by = "seurat_clusters", label = TRUE, repel = TRUE)
p_candidates <- DimPlot(seob, group.by = "candidate_type", label = TRUE, repel = TRUE)
p_all <- (p_clusters | p_candidates) / p_marker +
  plot_annotation(title = paste(sample, "| resolution =", RESOLUTION, "| CellBender candidate labels"))

ggsave(file.path(OUT_DIR, "candidate_annotation.pdf"), p_all, width = 16, height = 12)
write.csv(candidate_table, file.path(OUT_DIR, "candidate_annotation.csv"), row.names = FALSE)
write.csv(scores, file.path(OUT_DIR, "all_type_scores.csv"), row.names = FALSE)
write.csv(marker_stats, file.path(OUT_DIR, "marker_expression.csv"), row.names = FALSE)
saveRDS(seob, file.path(OUT_DIR, paste0(sample, "_candidate_annotation.rds")))
print(candidate_table)
cat("\nFinished:", OUT_DIR, "\n")
