# ============================================================
# Step 14B：检查同一组织/时期 Rep1、Rep2 的一致性
#
# 输入：Step 14 保存的 11 个组织/时期 Seurat 对象
#
# 本脚本只做两项检查：
# 1. 比较 Rep1、Rep2 的 nCount_RNA 和 nFeature_RNA 分布
# 2. 汇总原始 counts，计算 Rep1、Rep2 的 pseudobulk Pearson 相关性
#
# 输出：
# 1. 每个组织/时期各自的两张 PDF
# 2. 所有组织/时期的小提琴图总览 PDF
# 3. 所有组织/时期的 Pearson 散点图总览 PDF
# 4. Pearson 相关系数汇总表
#
# 本脚本不会修改或覆盖 Step 14 的 Seurat 对象。
# ============================================================

rm(list = ls())

library(Seurat)
library(ggplot2)
library(patchwork)

ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"

INPUT_RDS <- file.path(
  ROOT,
  "results/step14_merge_replicates/all_tissues_resolution_candidates.rds"
)

OUT_DIR <- file.path(
  ROOT,
  "results/step14_replicate_QC"
)

dir.create(
  OUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# Step 14B.1：读取 11 个组织/时期对象
# ============================================================

group_list <- readRDS(INPUT_RDS)

if (is.null(names(group_list)) || any(names(group_list) == "")) {
  stop("group_list 中的对象必须带有组织或时期名称")
}

groups <- names(group_list)

cat("需要检查的对象：\n")
print(groups)


# ============================================================
# Step 14B.2：分别绘制 Rep1、Rep2 的 UMI 和基因数分布
# ============================================================

feature_plots <- list()

for (group in groups) {
  cat("\nStep 14B.2 |", group, "\n")

  obj <- group_list[[group]]

  required_metadata <- c("sample", "nCount_RNA", "nFeature_RNA")
  missing_metadata <- setdiff(required_metadata, colnames(obj[[]]))

  if (length(missing_metadata) > 0) {
    stop(group, " 缺少 metadata 列：",
         paste(missing_metadata, collapse = ", "))
  }

  if (anyNA(obj[[]][, required_metadata])) {
    stop(group, " 的 sample、nCount_RNA 或 nFeature_RNA 中存在 NA")
  }

  sample_names <- sort(unique(as.character(obj$sample)))

  if (length(sample_names) != 2L) {
    stop(group, " 必须正好包含两个重复；当前为：",
         paste(sample_names, collapse = ", "))
  }

  group_dir <- file.path(OUT_DIR, group)
  dir.create(group_dir, recursive = TRUE, showWarnings = FALSE)

  p <- VlnPlot(
    obj,
    features = c("nCount_RNA", "nFeature_RNA"),
    group.by = "sample",
    pt.size = 0,
    log = TRUE,
    ncol = 2
  ) +
    plot_annotation(
      title = group,
      subtitle = paste(sample_names, collapse = " vs ")
    )

  # 包装后再放入总览图，保留当前对象的标题和副标题。
  feature_plots[[group]] <- wrap_elements(full = p)

  ggsave(
    filename = file.path(group_dir, "UMI_and_features_by_replicate.pdf"),
    plot = p,
    width = 11,
    height = 5,
    units = "in"
  )
}


# ============================================================
# Step 14B.3：计算每个组织/时期的 pseudobulk Pearson 相关性
#
# AggregateExpression 按 sample 汇总原始 RNA counts。
# 随后按各自文库大小转换为 CPM，再进行 log2(CPM + 1) 和 Pearson 计算。
# 仅保留至少在一个重复中达到 1 CPM 的基因，减少极低计数噪声。
# keep 只用于本次相关性计算，不会从 Seurat 对象中删除基因。
# ============================================================

pearson_plots <- list()
pearson_summary <- list()

for (group in groups) {
  cat("\nStep 14B.3 |", group, "\n")

  obj <- group_list[[group]]
  DefaultAssay(obj) <- "RNA"

  sample_names <- sort(unique(as.character(obj$sample)))

  pb_counts <- AggregateExpression(
    obj,
    assays = "RNA",
    group.by = "sample",
    return.seurat = FALSE,
    verbose = FALSE
  )$RNA

  # pseudobulk 只有两个样本，将其转成普通矩阵不会占用大量内存。
  pb_counts <- as.matrix(pb_counts)

  if (ncol(pb_counts) != 2L) {
    stop(group, " 聚合后必须正好得到两个 pseudobulk 样本")
  }

  # Seurat 会把分组名称中的下划线替换为连字符：
  # Culm_Rep1 -> Culm-Rep1，Culm_Rep2 -> Culm-Rep2。
  # 先用 Seurat 实际生成的列名排序，再恢复原始样本名。
  pb_column_names <- gsub("_", "-", sample_names, fixed = TRUE)

  if (!all(pb_column_names %in% colnames(pb_counts))) {
    stop(
      group,
      " 的 pseudobulk 列名无法匹配。实际列名：",
      paste(colnames(pb_counts), collapse = ", "),
      "；预期列名：",
      paste(pb_column_names, collapse = ", ")
    )
  }

  pb_counts <- pb_counts[, pb_column_names, drop = FALSE]
  colnames(pb_counts) <- sample_names
  library_sizes <- colSums(pb_counts)

  if (any(library_sizes == 0)) {
    stop(group, " 存在总 counts 为 0 的重复")
  }

  pb_cpm <- sweep(pb_counts, 2, library_sizes, "/") * 1e6
  pb_logcpm <- log2(pb_cpm + 1)

  keep <- rowSums(pb_cpm >= 1) >= 1

  if (sum(keep) < 2L) {
    stop(group, " 可用于 Pearson 相关性计算的基因不足")
  }

  pearson_r <- cor(
    pb_logcpm[keep, 1],
    pb_logcpm[keep, 2],
    method = "pearson"
  )

  if (!is.finite(pearson_r)) {
    stop(group, " 的 Pearson 相关系数无法计算")
  }

  plot_data <- data.frame(
    sample_1 = pb_logcpm[keep, 1],
    sample_2 = pb_logcpm[keep, 2]
  )

  p <- ggplot(
    plot_data,
    aes(x = sample_1, y = sample_2)
  ) +
    geom_point(
      color = "#2C7FB8",
      alpha = 0.30,
      size = 0.45
    ) +
    geom_abline(
      intercept = 0,
      slope = 1,
      color = "red",
      linewidth = 0.5
    ) +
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
    theme(
      plot.title = element_text(face = "bold"),
      plot.subtitle = element_text(size = 9)
    )

  pearson_plots[[group]] <- p

  pearson_summary[[group]] <- data.frame(
    analysis_group = group,
    sample_1 = sample_names[1],
    sample_2 = sample_names[2],
    cells_sample_1 = sum(as.character(obj$sample) == sample_names[1]),
    cells_sample_2 = sum(as.character(obj$sample) == sample_names[2]),
    genes_used = sum(keep),
    pearson_r = pearson_r,
    row.names = NULL
  )

  group_dir <- file.path(OUT_DIR, group)

  ggsave(
    filename = file.path(group_dir, "pseudobulk_Pearson.pdf"),
    plot = p,
    width = 7,
    height = 6,
    units = "in"
  )
}


# ============================================================
# Step 14B.4：保存两张总览 PDF 和 Pearson 汇总表
# ============================================================

all_feature_plots <- wrap_plots(
  feature_plots,
  ncol = 2
) +
  plot_annotation(
    title = "Replicate QC: nCount_RNA and nFeature_RNA"
  )

ggsave(
  filename = file.path(OUT_DIR, "all_groups_UMI_and_features.pdf"),
  plot = all_feature_plots,
  width = 20,
  height = 28,
  units = "in",
  limitsize = FALSE
)

all_pearson_plots <- wrap_plots(
  pearson_plots,
  ncol = 3
) +
  plot_annotation(
    title = "Replicate QC: pseudobulk Pearson correlation"
  )

ggsave(
  filename = file.path(OUT_DIR, "all_groups_pseudobulk_Pearson.pdf"),
  plot = all_pearson_plots,
  width = 18,
  height = 22,
  units = "in",
  limitsize = FALSE
)

pearson_summary <- do.call(
  rbind,
  pearson_summary
)

rownames(pearson_summary) <- NULL

write.csv(
  pearson_summary,
  file = file.path(OUT_DIR, "pseudobulk_Pearson_summary.csv"),
  row.names = FALSE
)

print(pearson_summary)

cat("\nStep 14B finished:", OUT_DIR, "\n")
