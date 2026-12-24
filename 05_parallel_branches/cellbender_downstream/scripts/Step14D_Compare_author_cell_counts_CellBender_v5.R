# ============================================================
# Step 14D：CellBender版，各阶段细胞数与作者最终对象比较
# 同器官的 Rep1、Rep2 求和，再与附件中的作者8器官数量比较。
# 只读取统计和对象，不修改 Step13、Step14 的结果。
# ============================================================

rm(list = ls())
library(Seurat)
library(ggplot2)
library(patchwork)
library(gridExtra)

# Step 14D.1：输入、输出和作者参照
ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"
STEP13_CSV <- file.path(
  ROOT, "results/analysis_2026/step13_QC_DoubletFinder_cellbender/all_samples_doublet_summary.csv"
)
STEP14_RDS <- file.path(
  ROOT, "results/analysis_2026/step14_merge_replicates_cellbender/all_tissues_resolution_candidates.rds"
)
OUT_DIR <- file.path(ROOT, "results/analysis_2026/step14D_author_cell_counts_cellbender")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
DIFF_THRESHOLD <- 10  # 相差百分比的查看参考，不是QC通过标准。

groups <- c(
  "Culm", "Flag_Leaf", "Leaf", "Root", "SAM", "Tiller_Bud",
  "SP", "Spikelet", "Spikelet_s3", "Spikelet_s4", "Spikelet_s6"
)
author_counts <- data.frame(
  analysis_group = groups[1:8],
  author_tissue = c("ST", "Flag", "leaf", "Root", "SAM", "Bud", "SP", "Seed"),
  author_cells = c(19740, 4394, 13771, 31108, 13791, 8858, 17457, 6276)
)

# 左侧是报告中的阶段名，右侧是 Step13 汇总表对应的列名。
# After_MAD 包含 Step13.2 的200–8000范围和MAD两项过滤。
# After_QC 是追加500 genes + 1000 UMI后的数量（原表的Total）。
stage_columns <- c(
  ARC_filtered = "ARC_filtered",
  CellBender_filtered = "Cells_input",
  Created = "Cells_created",
  After_MAD = "Cells_after_MAD",
  After_QC = "Total",
  Singlets = "Singlet",
  Step14 = "Step14"
)
stages <- names(stage_columns)
sample_counts <- read.csv(STEP13_CSV, stringsAsFactors = FALSE)
required_columns <- c("Sample", unname(stage_columns[2:6]), "Doublet")
if (!all(required_columns %in% names(sample_counts))) {
  stop("Step13汇总表缺少列：", paste(setdiff(required_columns, names(sample_counts)), collapse = ", "))
}
expected_samples <- c(paste0(groups, "_Rep1"), paste0(groups, "_Rep2"))
if (anyDuplicated(sample_counts$Sample) || !setequal(sample_counts$Sample, expected_samples)) {
  stop("Step13汇总表应正好包含11个组织/时期的Rep1、Rep2，共22行")
}
numeric_counts <- sample_counts[, required_columns[-1], drop = FALSE]
if (!all(vapply(numeric_counts, is.numeric, logical(1))) ||
    any(!is.finite(as.matrix(numeric_counts))) || any(as.matrix(numeric_counts) < 0)) {
  stop("Step13细胞数必须是非负且非缺失的数值")
}
if (any(sample_counts$Total != sample_counts$Singlet + sample_counts$Doublet)) {
  stop("Step13的Total与Singlet + Doublet不一致，请先检查汇总表")
}
sample_counts$analysis_group <- sub("_Rep[0-9]+$", "", sample_counts$Sample)

# Step 14D.2：读取Cell Ranger filtered条形码数，补充CellBender前的阶段
# 每行是一个条形码；不用重新读取整个表达矩阵。
# raw矩阵包含大量空液滴，因此不把raw条形码数当作细胞数。
sample_counts$ARC_filtered <- NA_real_
for (i in seq_len(nrow(sample_counts))) {
  sample <- sample_counts$Sample[i]
  barcode_file <- file.path(
    ROOT, "results/cellranger_arc", sample,
    "outs/filtered_feature_bc_matrix/barcodes.tsv.gz"
  )
  if (file.exists(barcode_file)) {
    connection <- gzfile(barcode_file, open = "rt")
    sample_counts$ARC_filtered[i] <- length(readLines(connection))
    close(connection)
  } else {
    barcode_file <- sub("\\.gz$", "", barcode_file)
    if (file.exists(barcode_file)) {
      sample_counts$ARC_filtered[i] <- length(readLines(barcode_file))
    } else {
      warning(sample, " 缺少filtered条形码文件；ARC_filtered记为NA，继续其他阶段")
    }
  }
}

# Step 14D.3：合并两个重复的阶段统计，读取Step14实际细胞数
group_list <- readRDS(STEP14_RDS)
if (!all(groups %in% names(group_list))) stop("Step14列表缺少一个或多个组织/时期")
sample_counts$Step14 <- NA_real_
counts_table <- data.frame(
  analysis_group = groups,
  author_tissue = author_counts$author_tissue[match(groups, author_counts$analysis_group)],
  author_cells = author_counts$author_cells[match(groups, author_counts$analysis_group)]
)
for (stage in stages) counts_table[[stage]] <- NA_real_

for (i in seq_along(groups)) {
  group <- groups[i]
  cat("\n========== Step 14D |", group, "==========\n")
  obj <- group_list[[group]]
  ids <- paste0(group, c("_Rep1", "_Rep2"))
  if (!setequal(unique(as.character(obj$sample)), ids)) {
    stop(group, " 的Step14 sample列不能对应Rep1、Rep2")
  }
  actual_counts <- table(as.character(obj$sample))
  sample_counts$Step14[match(ids, sample_counts$Sample)] <- as.numeric(actual_counts[ids])
  s <- sample_counts[sample_counts$analysis_group == group, ]
  for (stage in stages) {
    values <- s[[stage_columns[[stage]]]]
    # 其中一个重复缺少记录时，不把它当成0，也不只汇总另一个重复。
    counts_table[i, stage] <- if (anyNA(values)) NA_real_ else sum(values)
  }
  stopifnot(counts_table$Step14[i] == ncol(obj))
}
rm(group_list, obj)  # 图片只使用上面的统计表。

# Step14仅合并、降维和聚类，预期数量应等于Step13 Singlets之和。
sample_counts$merge_difference <- sample_counts$Step14 - sample_counts$Singlet
counts_table$merge_difference <- counts_table$Step14 - counts_table$Singlets
if (any(sample_counts$merge_difference != 0)) {
  warning("Step14与Step13 Singlet数不一致，请检查是否读取了同一轮结果；差值已保存")
}

# Step 14D.4：每个阶段计算与作者的差值、百分比和比例
# difference_cells = 我的数量 - 作者数量；正数为多，负数为少。
# difference_percent = 100 * (我的数量 - 作者数量) / 作者数量。
# 作者只有最终参照数；早期阶段差异不能当作最终质量评价。
comparison_list <- list()
for (j in seq_along(stages)) {
  stage <- stages[j]
  tab <- counts_table[, c("analysis_group", "author_tissue", "author_cells")]
  tab$stage <- stage
  tab$cells <- counts_table[[stage]]
  tab$difference_cells <- tab$cells - tab$author_cells
  tab$difference_percent <- 100 * tab$difference_cells / tab$author_cells
  tab$ratio_to_author <- tab$cells / tab$author_cells
  tab$previous_stage_cells <- if (j == 1) NA_real_ else counts_table[[stages[j - 1]]]
  tab$change_from_previous <- tab$cells - tab$previous_stage_cells
  tab$count_assessment <- ifelse(
    is.na(tab$author_cells), "附件未提供作者参照",
    ifelse(is.na(tab$cells), "本阶段缺少数量记录",
      ifelse(abs(tab$difference_percent) <= DIFF_THRESHOLD,
        paste0("相差不超过", DIFF_THRESHOLD, "%"),
        ifelse(tab$difference_cells > 0,
          paste0("比作者多，超过", DIFF_THRESHOLD, "%"),
          paste0("比作者少，超过", DIFF_THRESHOLD, "%"))
      )
    )
  )
  comparison_list[[stage]] <- tab
}
comparison <- do.call(rbind, comparison_list)
row.names(comparison) <- NULL
comparison$stage <- factor(comparison$stage, levels = stages)
final_comparison <- comparison[comparison$stage == "Step14", ]
row.names(final_comparison) <- NULL
counts_table$Step14_difference_cells <- counts_table$Step14 - counts_table$author_cells
counts_table$Step14_difference_percent <- 100 * counts_table$Step14_difference_cells / counts_table$author_cells

write.csv(author_counts, file.path(OUT_DIR, "author_cells_reference.csv"), row.names = FALSE)
write.csv(sample_counts, file.path(OUT_DIR, "cell_counts_by_replicate.csv"), row.names = FALSE)
write.csv(counts_table, file.path(OUT_DIR, "cell_counts_all_stages.csv"), row.names = FALSE)
write.csv(comparison, file.path(OUT_DIR, "all_stages_vs_author.csv"), row.names = FALSE)
write.csv(final_comparison, file.path(OUT_DIR, "Step14_final_vs_author.csv"), row.names = FALSE)
writeLines(c(
  "作者参照来自用户附件，是最终公开obj的8器官细胞总数。",
  "每个阶段先将同器官的Rep1、Rep2求和，再与作者总数比较。",
  "difference_cells = 我的数量 - 作者数量；difference_percent以作者数量为分母。",
  "作者附件没有SP3/SP4/SP6的参照，这些组的差异保留NA。",
  paste0("相差", DIFF_THRESHOLD, "%只是数量查看参考，不是统计显著性或QC通过标准。"),
  "CellBender重新判断细胞条形码，ARC_filtered到CellBender_filtered的数量可能增加。",
  "After_MAD合并了宽松基因范围与MAD过滤；汇总表未记录二者各自独立的细胞数。",
  "After_QC追加500 genes + 1000 UMI；SCT/PCA/聚类/双胞分类本身不进一步删除细胞。",
  "Singlets是实际去双胞后的数量；Step14预期与Singlets之和相同。",
  "不能为接近作者数量而调整QC或双胞参数；仍需考虑输入、RNA/ATAC质控及细胞组成。"
), file.path(OUT_DIR, "比较说明.txt"))

# Step 14D.5：各阶段细胞数和相差百分比
# 图中使用英文，避免服务器默认PDF字体不支持中文。
comparison$analysis_group <- factor(comparison$analysis_group, levels = groups)
author_counts$analysis_group <- factor(author_counts$analysis_group, levels = groups)
p_stages <- ggplot(comparison, aes(x = stage, y = cells, group = analysis_group)) +
  geom_line(color = "#2C7FB8", linewidth = 0.6, na.rm = TRUE) +
  geom_point(color = "#2C7FB8", size = 2, na.rm = TRUE) +
  geom_text(aes(label = cells), vjust = -0.7, size = 2.5, na.rm = TRUE) +
  geom_hline(data = author_counts, aes(yintercept = author_cells),
             color = "#D73027", linetype = "dashed") +
  facet_wrap(~analysis_group, ncol = 3, scales = "free_y") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
  labs(title = "CellBender: cell counts across stages",
       subtitle = "Red dashed line: author final count; SP3/SP4/SP6: no author reference",
       x = NULL, y = "Cells (Rep1 + Rep2)") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

available <- comparison[!is.na(comparison$author_cells), ]
p_percent <- ggplot(available, aes(x = stage, y = difference_percent)) +
  geom_col(fill = "#2C7FB8", na.rm = TRUE) +
  geom_hline(yintercept = 0, color = "black") +
  geom_hline(yintercept = c(-DIFF_THRESHOLD, DIFF_THRESHOLD),
             color = "#D73027", linetype = "dashed") +
  facet_wrap(~analysis_group, ncol = 2, scales = "free_y") +
  labs(title = "Each stage versus author final count",
       subtitle = paste0("Dashed lines: +/-", DIFF_THRESHOLD, "% viewing reference"),
       x = NULL, y = "100 * (current - author) / author (%)") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Step 14D.6：最终Step14数量与作者比较
final_available <- available[available$stage == "Step14", ]
final_bars <- rbind(
  data.frame(analysis_group = final_available$analysis_group,
             source = "Author", cells = final_available$author_cells),
  data.frame(analysis_group = final_available$analysis_group,
             source = "CellBender Step14", cells = final_available$cells)
)
p_counts <- ggplot(final_bars, aes(analysis_group, cells, fill = source)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = cells), position = position_dodge(width = 0.8),
            vjust = -0.4, size = 3) +
  scale_fill_manual(values = c("Author" = "#999999", "CellBender Step14" = "#2C7FB8")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(title = "Final Step14 versus author", x = NULL, y = "Cells", fill = NULL) +
  theme_bw(base_size = 12) + theme(legend.position = "top")
p_final_percent <- ggplot(final_available, aes(analysis_group, difference_percent)) +
  geom_col(fill = "#2C7FB8") +
  geom_text(aes(label = paste0(round(difference_percent, 1), "%")),
            vjust = ifelse(final_available$difference_percent >= 0, -0.4, 1.3), size = 3) +
  geom_hline(yintercept = 0) +
  geom_hline(yintercept = c(-DIFF_THRESHOLD, DIFF_THRESHOLD),
             color = "#D73027", linetype = "dashed") +
  scale_y_continuous(expand = expansion(mult = c(0.2, 0.2))) +
  labs(x = NULL, y = "Difference (%)") + theme_bw(base_size = 12)
p_final <- (p_counts / p_final_percent) + plot_layout(heights = c(2, 1))

# Step 14D.7：保存PDF和一份四页总报告
# NA在PDF表格中显示为n/a，CSV仍保留NA，绝不替换成0。
display_table <- counts_table[, c("analysis_group", "author_cells", stages)]
display_table[] <- lapply(display_table, as.character)
display_table[is.na(display_table)] <- "n/a"
p_table <- wrap_elements(full = tableGrob(
  display_table, rows = NULL, theme = ttheme_minimal(base_size = 12)
)) + plot_annotation(title = "Cell counts by organ and stage (Rep1 + Rep2)")

ggsave(file.path(OUT_DIR, "all_stages_cell_counts.pdf"), p_stages,
       width = 18, height = 16, limitsize = FALSE)
ggsave(file.path(OUT_DIR, "all_stages_vs_author_percent.pdf"), p_percent,
       width = 16, height = 14, limitsize = FALSE)
ggsave(file.path(OUT_DIR, "Step14_final_vs_author.pdf"), p_final,
       width = 16, height = 11)
pdf(file.path(OUT_DIR, "Step14D_cell_counts_report.pdf"), width = 18, height = 16)
print(p_table)
print(p_stages)
print(p_percent)
print(p_final)
dev.off()
capture.output(sessionInfo(), file = file.path(OUT_DIR, "sessionInfo.txt"))
print(final_comparison[, c("analysis_group", "author_cells", "cells",
                          "difference_cells", "difference_percent", "count_assessment")])
cat("\n全部结果已保存：", OUT_DIR, "\n", sep = "")
