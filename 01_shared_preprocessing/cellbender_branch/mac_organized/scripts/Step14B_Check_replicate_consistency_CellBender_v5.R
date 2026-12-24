# ============================================================
# Step 14B：CellBender版，检查同组织/时期两个重复的一致性
# 输入：CellBender版Step14 保存的 group_list
# 检查：RNA UMI/基因数分布、RNA pseudobulk Pearson 相关性
# ============================================================

rm(list = ls())
library(Seurat)
library(ggplot2)
library(patchwork)

# Step 14B.1：读取新 Step14 结果
ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"
INPUT <- file.path(
  ROOT,
  "results/analysis_2026/step14_merge_replicates_cellbender/all_tissues_resolution_candidates.rds"
)
OUT_DIR <- file.path(ROOT, "results/analysis_2026/step14B_replicate_QC_cellbender")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

group_list <- readRDS(INPUT)
groups <- names(group_list)
MIN_CPM <- 1  # 至少在一个重复中达到1 CPM的基因用于相关性计算

feature_plots <- list()
pearson_plots <- list()
summary_list <- list()

# 一个循环依次检查全部组织/时期
for (group in groups) {
  cat("\n========== Step 14B |", group, "==========\n")
  obj <- group_list[[group]]
  sample_names <- sort(unique(as.character(obj$sample)))
  if (length(sample_names) != 2L) stop(group, " 应包含两个重复")

  group_dir <- file.path(OUT_DIR, group)
  dir.create(group_dir, recursive = TRUE, showWarnings = FALSE)

  # Step 14B.2：比较两个重复的CellBender RNA UMI和基因数分布
  # Step14 使用 SCT 做降维；这里仍检查 RNA counts 对应的 QC 指标。
  p_features <- VlnPlot(
    obj,
    features = c("nCount_RNA", "nFeature_RNA"),
    assay = "RNA", layer = "counts", group.by = "sample",
    pt.size = 0, log = TRUE, ncol = 2
  ) + plot_annotation(
    title = group,
    subtitle = paste(sample_names, collapse = " vs ")
  )

  ggsave(
    file.path(group_dir, "UMI_and_features_by_replicate.pdf"),
    p_features, width = 11, height = 5
  )
  # 包装整张双面板图，保留其标题，再放入总览图。
  feature_plots[[group]] <- wrap_elements(full = p_features)

  # Step 14B.3：按sample汇总CellBender RNA counts，形成两个pseudobulk
  pb_counts <- AggregateExpression(
    obj, assays = "RNA", group.by = "sample",
    return.seurat = FALSE, verbose = FALSE
  )$RNA
  pb_counts <- as.matrix(pb_counts)

  # Seurat 通常把样本名中的下划线改成短横线。
  # 按名称对应两个重复，不能只假定第1、2列的顺序。
  pb_names <- gsub("_", "-", sample_names, fixed = TRUE)
  if (all(sample_names %in% colnames(pb_counts))) pb_names <- sample_names
  if (ncol(pb_counts) != 2L || !all(pb_names %in% colnames(pb_counts))) {
    stop(group, " pseudobulk列名无法匹配：", paste(colnames(pb_counts), collapse = ", "))
  }
  pb_counts <- pb_counts[, pb_names, drop = FALSE]
  colnames(pb_counts) <- sample_names

  # Step 14B.4：按各自文库大小转换为 CPM，然后计算 log2(CPM + 1)
  library_sizes <- colSums(pb_counts)
  if (any(library_sizes <= 0)) stop(group, " 存在总 counts 为0的重复")
  pb_cpm <- sweep(pb_counts, 2, library_sizes, "/") * 1e6
  pb_logcpm <- log2(pb_cpm + 1)

  # 仅选择本次计算使用的基因，不从 Seurat 对象中删除基因。
  keep <- rowSums(pb_cpm >= MIN_CPM) >= 1
  if (sum(keep) < 2L) stop(group, " 用于相关性计算的基因不足")
  pearson_r <- cor(pb_logcpm[keep, 1], pb_logcpm[keep, 2], method = "pearson")
  if (!is.finite(pearson_r)) stop(group, " 无法计算 Pearson 相关系数")

  # Step 14B.5：绘制相关性散点图，每个点代表一个基因
  plot_data <- data.frame(
    rep1 = pb_logcpm[keep, 1],
    rep2 = pb_logcpm[keep, 2]
  )
  p_pearson <- ggplot(plot_data, aes(x = rep1, y = rep2)) +
    geom_point(color = "#2C7FB8", alpha = 0.30, size = 0.45) +
    geom_abline(intercept = 0, slope = 1, color = "red", linewidth = 0.5) +
    coord_equal() +
    labs(
      title = group,
      subtitle = paste0(
        sample_names[1], " vs ", sample_names[2],
        " | Pearson r = ", round(pearson_r, 3)
      ),
      x = paste0(sample_names[1], " | log2(CPM + 1)"),
      y = paste0(sample_names[2], " | log2(CPM + 1)")
    ) +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(face = "bold"),
          plot.subtitle = element_text(size = 9))

  ggsave(file.path(group_dir, "pseudobulk_Pearson.pdf"),
         p_pearson, width = 7, height = 6)
  pearson_plots[[group]] <- p_pearson

  # 每个组织记录一行统计结果
  summary_list[[group]] <- data.frame(
    analysis_group = group,
    sample_1 = sample_names[1], sample_2 = sample_names[2],
    cells_sample_1 = sum(obj$sample == sample_names[1]),
    cells_sample_2 = sum(obj$sample == sample_names[2]),
    genes_used = sum(keep), min_cpm = MIN_CPM, pearson_r = pearson_r
  )
}

# Step 14B.6：保存两张总览 PDF 和统计表
p_all_features <- wrap_plots(feature_plots, ncol = 2) +
  plot_annotation(title = "CellBender replicate QC: RNA UMI and detected genes")
ggsave(file.path(OUT_DIR, "all_groups_UMI_and_features.pdf"),
       p_all_features, width = 20, height = 28, limitsize = FALSE)

p_all_pearson <- wrap_plots(pearson_plots, ncol = 3) +
  plot_annotation(title = "CellBender replicate QC: pseudobulk Pearson correlation")
ggsave(file.path(OUT_DIR, "all_groups_pseudobulk_Pearson.pdf"),
       p_all_pearson, width = 18, height = 22, limitsize = FALSE)

pearson_summary <- do.call(rbind, summary_list)
row.names(pearson_summary) <- NULL
write.csv(pearson_summary, file.path(OUT_DIR, "pseudobulk_Pearson_summary.csv"),
          row.names = FALSE)
print(pearson_summary)
cat("\nFinished:", OUT_DIR, "\n")
