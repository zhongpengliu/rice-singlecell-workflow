# ============================================================
# Step 14D：检查作者对象是否满足 500 genes 和 1,000 UMI 下限
# 只读取和统计，不过滤、不修改作者对象。
# 检查的是对象当前 metadata，不能单独证明历史过滤流程。
# ============================================================

library(Seurat)

ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"
INPUT <- file.path(ROOT, "zuozhe/GSE232863_scRNA_omics.Rds")
OUT_DIR <- file.path(ROOT, "results/analysis_2026/step14D_author_RNA_QC_thresholds")

MIN_GENES <- 500
MIN_UMI <- 1000

# Step 14D.1：读取作者对象的细胞信息
obj <- readRDS(INPUT)
meta <- obj[[]]
required <- c("tissue", "sample", "nFeature_RNA", "nCount_RNA")
stopifnot(all(required %in% colnames(meta)))
stopifnot(!anyNA(meta$tissue), !anyNA(meta$sample))

# Step 14D.2：标记条件；恰好500 genes和1,000 UMI也满足下限
# 缺失指标的细胞单独统计，不归入满足或不满足类别。
known <- !is.na(meta$nFeature_RNA) & !is.na(meta$nCount_RNA)
low_genes <- known & meta$nFeature_RNA < MIN_GENES
low_umi <- known & meta$nCount_RNA < MIN_UMI
failed <- low_genes | low_umi

cell_table <- data.frame(
  tissue = as.character(meta$tissue),
  sample = as.character(meta$sample),
  总细胞数 = 1L,
  基因数不足500 = as.integer(low_genes),
  UMI不足1000 = as.integer(low_umi),
  两者都不足 = as.integer(low_genes & low_umi),
  总不满足数 = as.integer(failed),
  两个条件都满足 = as.integer(known & !failed),
  指标缺失 = as.integer(!known),
  check.names = FALSE
)

# Step 14D.3：按组织和样本汇总，再添加所有样本的合计行
by_sample <- aggregate(
  cell_table[, -(1:2)],
  by = cell_table[, 1:2],
  FUN = sum
)

total_row <- data.frame(
  tissue = "合计",
  sample = "全部样本",
  as.list(colSums(by_sample[, -(1:2)])),
  check.names = FALSE
)

summary_table <- rbind(by_sample, total_row)
summary_table$不满足比例_percent <- round(
  100 * summary_table$总不满足数 / summary_table$总细胞数, 2
)
row.names(summary_table) <- NULL

cat("\n整体统计：\n")
print(tail(summary_table, 1), row.names = FALSE)
cat("\n逐样本统计（最后一行为合计）：\n")
print(summary_table, row.names = FALSE)
if (interactive()) View(summary_table)

# Step 14D.4：列出具体不满足的细胞，并保存检查结果
failed_cells <- data.frame(
  cell = rownames(meta)[failed],
  meta[failed, required, drop = FALSE],
  row.names = NULL
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
write.csv(summary_table, file.path(OUT_DIR, "author_RNA_QC_by_sample_with_total.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
write.csv(failed_cells, file.path(OUT_DIR, "author_RNA_QC_failed_cells.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

cat("\n输出目录：", OUT_DIR, "\n")
# 总不满足数统计的是并集，不能将两项不足数直接相加。
# 总细胞数 = 总不满足数 + 两个条件都满足 + 指标缺失。
