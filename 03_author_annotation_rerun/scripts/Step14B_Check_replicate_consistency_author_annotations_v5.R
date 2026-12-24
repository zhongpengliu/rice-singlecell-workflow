# ============================================================
# Step 14B：检查作者注释流程中，同器官两个重复的一致性
# 输入：新 Step14 保存的 group_list
# 检查：RNA UMI/基因数、pseudobulk Pearson相关性、作者细胞类型比例
# RNA counts来自自己的ARC raw；不重新过滤、标准化或修改输入RDS。
# ============================================================

rm(list = ls())
library(Seurat)
library(ggplot2)
library(patchwork)

# Step 14B.1：读取新 Step14 结果
ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"
INPUT <- file.path(
  ROOT,
  "results/analysis_2026/step14_merge_replicates_author_arc_raw/annotated_list.rds"
)
OUT_DIR <- file.path(ROOT, "results/analysis_2026/step14B_replicate_QC_author_arc_raw")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

group_list <- readRDS(INPUT)
groups <- names(group_list)
if (length(groups) == 0) stop("输入列表没有命名的器官对象")
MIN_CPM <- 1  # 至少在一个重复中达到1 CPM的基因用于相关性计算

feature_plots <- list()
pearson_plots <- list()
proportion_plots <- list()
proportion_tables <- list()
summary_list <- list()

# 一个循环依次检查全部组织/时期
for (group in groups) {
  cat("\n========== Step 14B |", group, "==========\n")
  obj <- group_list[[group]]
  required <- c("sample", "cell_type", "nCount_RNA", "nFeature_RNA")
  if (!all(required %in% colnames(obj[[]]))) stop(group, " 缺少样本、作者注释或QC字段")
  if (anyNA(obj[[]][, required]) || any(obj$cell_type == "") || any(obj$nCount_RNA <= 0)) {
    stop(group, " 存在缺失注释/QC指标或RNA零计数，请先检查Step14")
  }
  DefaultAssay(obj) <- "RNA"
  sample_names <- sort(unique(as.character(obj$sample)))
  if (length(sample_names) != 2L) stop(group, " 应包含两个重复")

  group_dir <- file.path(OUT_DIR, group)
  dir.create(group_dir, recursive = TRUE, showWarnings = FALSE)

  # Step 14B.2：比较两个重复的原始 RNA UMI 和基因数分布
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

  # Step 14B.3：按 sample 汇总原始 RNA counts，形成两个 pseudobulk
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
    gene = rownames(pb_logcpm)[keep],
    rep1 = pb_logcpm[keep, 1],
    rep2 = pb_logcpm[keep, 2]
  )
  # 保存散点对应的基因及log2(CPM+1)，rep1/rep2对应sample_names的顺序。
  expression_table <- plot_data
  names(expression_table)[2:3] <- sample_names
  write.csv(expression_table, file.path(group_dir, "pseudobulk_logCPM_genes_used.csv"),
            row.names = FALSE)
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

  # Step 14B.6：统计作者cell_type在各重复中的数量和比例
  # 分母是当前重复的全部细胞数，各重复内的比例之和为100%。
  proportion_table <- as.data.frame(table(
    sample = factor(obj$sample, levels = sample_names), cell_type = obj$cell_type
  ))
  names(proportion_table)[3] <- "n_cells"
  proportion_table$proportion_percent <- 100 * proportion_table$n_cells /
    ave(proportion_table$n_cells, proportion_table$sample, FUN = sum)
  proportion_table$analysis_group <- group
  proportion_table <- proportion_table[, c(
    "analysis_group", "sample", "cell_type", "n_cells", "proportion_percent"
  )]

  p_proportion <- ggplot(
    proportion_table, aes(x = cell_type, y = proportion_percent, fill = sample)
  ) +
    geom_col(position = "dodge", width = 0.7) +
    coord_flip() +
    scale_fill_manual(values = c("#2C7FB8", "#F28E2B")) +
    labs(title = group, subtitle = "Author cell types: proportion within each replicate",
         x = NULL, y = "Cell proportion (%)", fill = "Sample") +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(face = "bold"), legend.position = "bottom")

  ggsave(file.path(group_dir, "cell_type_proportions.pdf"),
         p_proportion, width = 11, height = 8)
  write.csv(proportion_table, file.path(group_dir, "cell_type_proportions.csv"),
            row.names = FALSE)
  proportion_plots[[group]] <- p_proportion
  proportion_tables[[group]] <- proportion_table

  # 每个组织记录一行统计结果
  summary_list[[group]] <- data.frame(
    analysis_group = group,
    sample_1 = sample_names[1], sample_2 = sample_names[2],
    cells_sample_1 = sum(obj$sample == sample_names[1]),
    cells_sample_2 = sum(obj$sample == sample_names[2]),
    genes_used = sum(keep), min_cpm = MIN_CPM, pearson_r = pearson_r
  )
}

# Step 14B.7：保存三张总览PDF和统计表
p_all_features <- wrap_plots(feature_plots, ncol = 2) +
  plot_annotation(title = "Replicate QC: RNA UMI and detected genes")
ggsave(file.path(OUT_DIR, "all_groups_UMI_and_features.pdf"),
       p_all_features, width = 20, height = 22, limitsize = FALSE)

p_all_pearson <- wrap_plots(pearson_plots, ncol = 3) +
  plot_annotation(title = "Replicate QC: pseudobulk Pearson correlation")
ggsave(file.path(OUT_DIR, "all_groups_pseudobulk_Pearson.pdf"),
       p_all_pearson, width = 18, height = 18, limitsize = FALSE)

p_all_proportions <- wrap_plots(proportion_plots, ncol = 2) +
  plot_annotation(title = "Replicate QC: author cell type proportions")
ggsave(file.path(OUT_DIR, "all_groups_cell_type_proportions.pdf"),
       p_all_proportions, width = 22, height = 28, limitsize = FALSE)

all_proportions <- do.call(rbind, proportion_tables)
row.names(all_proportions) <- NULL
write.csv(all_proportions, file.path(OUT_DIR, "all_groups_cell_type_proportions.csv"),
          row.names = FALSE)

pearson_summary <- do.call(rbind, summary_list)
row.names(pearson_summary) <- NULL
write.csv(pearson_summary, file.path(OUT_DIR, "pseudobulk_Pearson_summary.csv"),
          row.names = FALSE)
print(pearson_summary)
capture.output(sessionInfo(), file = file.path(OUT_DIR, "sessionInfo.txt"))
cat("\nFinished:", OUT_DIR, "\n")
