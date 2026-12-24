# ============================================================
# Step 13：检查Flag_Leaf零匹配；不筛选矩阵、不赋值注释。
# 比较完整barcode与16位序列，检查两份重复的对应关系。
# 16位序列重叠仅用于诊断，不能单独证明细胞属于同一重复。
# ============================================================

library(Seurat)
ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"
OUT_DIR <- file.path(ROOT, "results/analysis_2026/step13_author_cells_cellbender")
author_table <- readRDS(file.path(OUT_DIR, "author_cell_annotations.rds"))

a1 <- author_table[author_table$author_sample == "Flag_1", , drop = FALSE]
a2 <- author_table[author_table$author_sample == "Flag_2", , drop = FALSE]
stopifnot(nrow(a1) > 0, nrow(a2) > 0)

cat("\n作者Flag_1细胞ID和提取后的barcode：\n")
print(head(a1[, c("author_cell_id", "author_sample", "sample", "barcode")], 10),
      row.names = FALSE)
cat("\n作者Flag_2细胞ID和提取后的barcode：\n")
print(head(a2[, c("author_cell_id", "author_sample", "sample", "barcode")], 10),
      row.names = FALSE)
cat("\n作者Flag_1 barcode后缀：\n")
print(table(sub("^[ACGT]{16}", "", a1$barcode)))
cat("\n作者Flag_2 barcode后缀：\n")
print(table(sub("^[ACGT]{16}", "", a2$barcode)))

checks <- list()
for (sample in c("Flag_Leaf_Rep1", "Flag_Leaf_Rep2")) {
  x <- Read10X_h5(file.path(
    ROOT, "results/cellbender_qc", sample,
    "outs/cellbender_output_filtered_seurat.h5"
  ))
  if (is.list(x)) x <- x[["Gene Expression"]]
  if (is.null(x)) stop(sample, " 缺少Gene Expression")
  b <- colnames(x)
  if (!all(grepl("^[ACGT]{16}-[0-9]+$", b))) {
    print(head(b, 10))
    stop(sample, " 输入barcode格式与预期不同，请保留原名核对")
  }

  cat("\n输入样本：", sample, "\n")
  print(head(b, 10))
  cat("输入barcode后缀：\n")
  print(table(sub("^[ACGT]{16}", "", b)))
  cat("输入16位序列重复数：", sum(duplicated(substr(b, 1, 16))), "\n")

  checks[[sample]] <- data.frame(
    输入样本 = sample,
    输入细胞数 = length(b),
    作者Flag1细胞数 = nrow(a1),
    作者Flag1完整匹配数 = sum(a1$barcode %in% b),
    作者Flag1仅序列匹配数 = sum(substr(a1$barcode, 1, 16) %in% substr(b, 1, 16)),
    作者Flag2细胞数 = nrow(a2),
    作者Flag2完整匹配数 = sum(a2$barcode %in% b),
    作者Flag2仅序列匹配数 = sum(substr(a2$barcode, 1, 16) %in% substr(b, 1, 16)),
    check.names = FALSE
  )
  rm(x)
  gc()
}

match_check <- do.call(rbind, checks)
row.names(match_check) <- NULL
cat("\n两份重复的匹配检查：\n")
print(match_check, row.names = FALSE)
write.csv(match_check, file.path(OUT_DIR, "Flag_Leaf_barcode_check.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
# 请将作者ID示例、barcode后缀统计和match_check输出一起核对。
