# ============================================================
# Step 13：定位Root作者细胞在哪个输入文件中缺失
# 只读取H5的barcode，不加载表达矩阵、不筛选或修改对象。
# 同一样本内比较16位序列，因为作者Root后缀为-6/-7，输入为-1。
# 完整/raw矩阵可能包含空液滴，条形码数不等于有效细胞数。
# ============================================================

library(hdf5r)

ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"
AUTHOR_DIR <- file.path(ROOT, "results/analysis_2026/step13_author_cells_cellbender")
OUT_DIR <- file.path(ROOT, "results/analysis_2026/step13_root_barcode_check")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# 第一部分：读取此前从作者obj导出的信息
author_table <- readRDS(file.path(AUTHOR_DIR, "author_cell_annotations.rds"))
summary_list <- list()

# 第二部分：分别检查Root的两个重复、五份矩阵
for (sample in c("Root_Rep1", "Root_Rep2")) {
  cat("\n==========", sample, "==========\n")
  a <- author_table[author_table$sample == sample, , drop = FALSE]
  if (nrow(a) == 0) stop(sample, " 作者对应表没有该样本")
  if (!all(grepl("^[ACGT]{16}-[0-9]+$", a$barcode))) {
    stop(sample, " 作者barcode格式异常，请先检查")
  }
  author_sequence <- substr(a$barcode, 1, 16)
  if (anyDuplicated(author_sequence)) stop(sample, " 作者16位序列有重复")
  cat("作者细胞数：", nrow(a), "\n")

  cb_dir <- file.path(ROOT, "results/cellbender_qc", sample, "outs")
  arc_dir <- file.path(ROOT, "results/cellranger_arc", sample, "outs")
  files <- c(
    ARC_raw = file.path(arc_dir, "raw_feature_bc_matrix.h5"),
    ARC_filtered = file.path(arc_dir, "filtered_feature_bc_matrix.h5"),
    CellBender_full = file.path(cb_dir, "cellbender_output.h5"),
    CellBender_filtered = file.path(cb_dir, "cellbender_output_filtered.h5"),
    CellBender_Seurat = file.path(cb_dir, "cellbender_output_filtered_seurat.h5")
  )

  # detail每行是一个作者细胞；新增列记录它是否在各份矩阵中。
  detail <- a
  for (source in names(files)) {
    path <- files[[source]]
    cat("检查：", source, "\n")

    # 文件缺失记为NA，不当作零匹配。
    if (!file.exists(path)) {
      detail[[source]] <- NA
      summary_list[[paste(sample, source)]] <- data.frame(
        sample = sample, source = source, status = "文件缺失",
        作者细胞数 = nrow(a), 输入条形码数 = NA_integer_,
        匹配数 = NA_integer_, 作者未匹配数 = NA_integer_,
        匹配率_percent = NA_real_, 输入后缀 = NA_character_,
        input_file = path, check.names = FALSE
      )
      next
    }

    # 只读取条形码这一小块数据；以只读模式打开H5。
    h5 <- H5File$new(path, mode = "r")
    b <- h5[["matrix/barcodes"]]$read()
    h5$close_all()
    b <- as.character(b)
    if (!all(grepl("^[ACGT]{16}-[0-9]+$", b))) {
      stop(sample, " | ", source, " 的barcode格式异常")
    }
    input_sequence <- substr(b, 1, 16)
    if (anyDuplicated(input_sequence)) {
      stop(sample, " | ", source, " 存在重复16位序列，不能忽略GEM后缀")
    }
    present <- author_sequence %in% input_sequence
    detail[[source]] <- present

    summary_list[[paste(sample, source)]] <- data.frame(
      sample = sample, source = source, status = "已读取",
      作者细胞数 = nrow(a), 输入条形码数 = length(b),
      匹配数 = sum(present), 作者未匹配数 = sum(!present),
      匹配率_percent = round(100 * mean(present), 2),
      输入后缀 = paste(unique(sub("^[ACGT]{16}", "", b)), collapse = ","),
      input_file = path, check.names = FALSE
    )
  }

  # 保存逐细胞存在性，便于精确追踪缺失集合，而不只比较总数。
  write.csv(detail, file.path(OUT_DIR, paste0(sample, "_author_cells_presence.csv")),
            row.names = FALSE, fileEncoding = "UTF-8")
  missing <- !is.na(detail$CellBender_Seurat) & !detail$CellBender_Seurat
  write.csv(detail[missing, , drop = FALSE],
            file.path(OUT_DIR, paste0(sample, "_author_cells_missing_from_input.csv")),
            row.names = FALSE, fileEncoding = "UTF-8")
}

# 第三部分：打印、保存汇总结果
root_check <- do.call(rbind, summary_list)
row.names(root_check) <- NULL
print(root_check[, setdiff(names(root_check), "input_file")], row.names = FALSE)
if (interactive()) View(root_check)
write.csv(root_check, file.path(OUT_DIR, "Root_barcode_match_summary.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
cat("\n输出目录：", OUT_DIR, "\n")
# 请提供root_check打印结果，再决定是否需要改变输入或后续处理。
# barcode出现在CellBender完整输出中，不代表其RNA counts一定已经校正。
