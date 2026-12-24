# ============================================================
# Step 13：合并已保存的 doublet.csv（辅助脚本）
# 不重新运行 Seurat 或 DoubletFinder
# 适用于已经完成 Step 13.9、已经清空环境，或者只需要补总表的情况
# 支持原脚本的 Var1/Freq 两列表，也支持修订版的 Class/Cells 两列表
# ============================================================

ROOT <- "/public/.lzp-bak/rice_singlecell_atlas"
OUT_DIR <- file.path(ROOT, "results/step13_QC_DoubletFinder")

sample_dirs <- list.dirs(OUT_DIR, recursive = FALSE)
csv_files <- file.path(sample_dirs, "doublet.csv")
csv_files <- csv_files[file.exists(csv_files)]
if (length(csv_files) == 0) stop("没有找到各样本的 doublet.csv，请检查 OUT_DIR")

doublet_summary <- do.call(rbind, lapply(csv_files, function(csv_file) {
  sample <- basename(dirname(csv_file))
  counts <- read.csv(csv_file, stringsAsFactors = FALSE)

  # 两种格式都是第一列分类、第二列数量
  if (ncol(counts) != 2) stop(sample, "：doublet.csv 应当只有分类和数量两列")
  names(counts) <- c("Class", "Cells")
  if (anyNA(counts) || !all(counts$Class %in% c("Singlet", "Doublet")) ||
      !is.numeric(counts$Cells) || any(!is.finite(counts$Cells)) ||
      any(counts$Cells < 0 | counts$Cells != round(counts$Cells))) {
    stop(sample, "：doublet.csv 的分类或数量无效")
  }

  # 旧表可能没有 Doublet 这一行；sum(numeric(0)) 会返回 0
  singlet <- sum(counts$Cells[counts$Class == "Singlet"])
  doublet <- sum(counts$Cells[counts$Class == "Doublet"])
  total <- singlet + doublet
  if (total == 0) stop(sample, "：doublet.csv 中的总细胞数为 0")

  data.frame(
    Sample = sample,
    Total = total,
    Singlet = singlet,
    Doublet = doublet,
    Doublet_percent = round(100 * doublet / total, 2),
    row.names = NULL
  )
}))

print(doublet_summary)
write.csv(doublet_summary, file.path(OUT_DIR, "all_samples_doublet_summary.csv"),
          row.names = FALSE)
cat("已合并", nrow(doublet_summary), "个样本的表，请核对 Sample 列是否齐全。\n")
