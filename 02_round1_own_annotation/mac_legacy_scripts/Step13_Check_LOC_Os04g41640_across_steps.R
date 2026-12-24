# ============================================================
# Step 13：检查 LOC_Os04g41640 从原始矩阵到 Step 15 在哪里消失（辅助脚本）
#
# 检查顺序：
# 1. Cell Ranger 原始矩阵
# 2. 用 Step 13.1 相同参数临时重建 Seurat 对象
# 3. Step 13 单样本最终 RDS
# 4. Step 13 总列表 RDS
# 5. Step 14 的 Spikelet_s4 对象
# 6. Step 15 的 Spikelet_s4 注释对象（如果已经保存）
#
# 本脚本只读取和检查，不会修改现有 Seurat 对象。
# ============================================================

rm(list = ls())

library(Seurat)
library(Matrix)


# ============================================================
# 路径和需要检查的基因
# ============================================================

ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"

GENE_RAW_PATTERN <- "^LOC[_-]Os04g41640$"
GENE_SEURAT <- "LOC-Os04g41640"

samples_check <- c(
  "Spikelet_s4_Rep1",
  "Spikelet_s4_Rep2"
)

STEP13_DIR <- file.path(
  ROOT,
  "results/step13_QC_DoubletFinder"
)

STEP14_RDS <- file.path(
  ROOT,
  "results/step14_merge_replicates/all_tissues_resolution_candidates.rds"
)

STEP15_RDS <- file.path(
  ROOT,
  "results/step15_manual_annotation/annotated_list.rds"
)

OUT_DIR <- file.path(
  ROOT,
  "results/marker_trace"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)


# ============================================================
# 用于检查 Seurat 对象的简单函数
# ============================================================

check_seurat_gene <- function(obj, stage, object_name) {

  present <- GENE_SEURAT %in% rownames(obj[["RNA"]])

  result <- data.frame(
    stage = stage,
    object = object_name,
    gene = GENE_SEURAT,
    present = present,
    positive_cells = NA_integer_,
    total_UMI = NA_real_,
    stringsAsFactors = FALSE
  )

  if (present) {
    counts <- LayerData(
      obj,
      assay = "RNA",
      layer = "counts"
    )

    gene_counts <- counts[GENE_SEURAT, ]

    result$positive_cells <- as.integer(sum(gene_counts > 0))
    result$total_UMI <- as.numeric(sum(gene_counts))

    if ("sample" %in% colnames(obj[[]])) {
      positive_by_sample <- tapply(
        as.numeric(gene_counts > 0),
        as.character(obj$sample),
        sum
      )

      cat("按重复统计阳性细胞：\n")
      print(positive_by_sample)
    }
  }

  cat("\n", stage, " | ", object_name, "\n", sep = "")
  print(result)

  result
}


all_results <- list()


# ============================================================
# 检查 1：Cell Ranger 原始矩阵
# ============================================================

for (sample in samples_check) {

  cat(
    "\n============================================================",
    "\n检查原始矩阵 | ", sample,
    "\n============================================================\n",
    sep = ""
  )

  matrix_dir <- file.path(
    ROOT,
    "results/cellranger_arc",
    sample,
    "outs/filtered_feature_bc_matrix"
  )

  x <- Read10X(matrix_dir)

  if (is.list(x)) {
    x <- x[["Gene Expression"]]
  }

  if (is.null(x)) {
    stop(sample, " 缺少 Gene Expression 矩阵")
  }

  gene_hit <- grep(
    GENE_RAW_PATTERN,
    rownames(x),
    value = TRUE
  )

  if (length(gene_hit) == 0L) {
    similar_names <- grep(
      "Os04g41640",
      rownames(x),
      value = TRUE
    )

    cat("原始矩阵中没有找到精确基因名。\n")
    cat("相似名称：\n")
    print(similar_names)

    raw_result <- data.frame(
      stage = "Cell Ranger filtered matrix",
      object = sample,
      gene = GENE_SEURAT,
      present = FALSE,
      positive_cells = NA_integer_,
      total_UMI = NA_real_,
      stringsAsFactors = FALSE
    )
  } else {
    detected_cells <- as.integer(
      Matrix::rowSums(x[gene_hit, , drop = FALSE] > 0)
    )

    total_umi <- as.numeric(
      Matrix::rowSums(x[gene_hit, , drop = FALSE])
    )

    raw_result <- data.frame(
      stage = "Cell Ranger filtered matrix",
      object = sample,
      gene = gene_hit,
      present = TRUE,
      positive_cells = detected_cells,
      total_UMI = total_umi,
      stringsAsFactors = FALSE
    )

    print(raw_result)

    if (detected_cells < 50L) {
      cat(
        "结论：阳性细胞少于 50，",
        "Step 13.1 的 min.cells = 50 会删除这个基因。\n",
        sep = ""
      )
    } else {
      cat(
        "结论：阳性细胞不少于 50，",
        "理论上不应被 min.cells = 50 删除。\n",
        sep = ""
      )
    }
  }

  all_results[[paste0("raw_", sample)]] <- raw_result


  # ============================================================
  # 检查 2：用 Step 13.1 相同参数临时重建对象
  # ============================================================

  rownames(x) <- gsub("_", "-", rownames(x), fixed = TRUE)

  temporary_seurat <- CreateSeuratObject(
    x,
    project = sample,
    min.cells = 50,
    min.features = 200
  )

  all_results[[paste0("step13_1_", sample)]] <- check_seurat_gene(
    temporary_seurat,
    stage = "Step 13.1 temporary reconstruction",
    object_name = sample
  )

  rm(x, temporary_seurat)
  gc()
}


# ============================================================
# 检查 3：Step 13 保存的两个单样本 RDS
# ============================================================

for (sample in samples_check) {

  sample_rds <- file.path(
    STEP13_DIR,
    sample,
    paste0(sample, "_QC_DoubletFinder.rds")
  )

  if (!file.exists(sample_rds)) {
    stop("找不到 Step 13 单样本 RDS：", sample_rds)
  }

  obj <- readRDS(sample_rds)

  all_results[[paste0("step13_sample_", sample)]] <- check_seurat_gene(
    obj,
    stage = "Step 13 single-sample final RDS",
    object_name = sample
  )

  rm(obj)
  gc()
}


# ============================================================
# 检查 4：Step 13 总列表 RDS
# ============================================================

step13_list_rds <- file.path(
  STEP13_DIR,
  "all_samples_QC_DoubletFinder.rds"
)

seob_list <- readRDS(step13_list_rds)

for (sample in samples_check) {
  all_results[[paste0("step13_list_", sample)]] <- check_seurat_gene(
    seob_list[[sample]],
    stage = "Step 13 seob_list",
    object_name = sample
  )
}

rm(seob_list)
gc()


# ============================================================
# 检查 5：Step 14 的 Spikelet_s4 对象
# ============================================================

group_list <- readRDS(STEP14_RDS)

all_results[["step14_Spikelet_s4"]] <- check_seurat_gene(
  group_list[["Spikelet_s4"]],
  stage = "Step 14 group_list",
  object_name = "Spikelet_s4"
)

rm(group_list)
gc()


# ============================================================
# 检查 6：Step 15 的 Spikelet_s4 对象
# ============================================================

if (file.exists(STEP15_RDS)) {
  annotated_list <- readRDS(STEP15_RDS)

  all_results[["step15_Spikelet_s4"]] <- check_seurat_gene(
    annotated_list[["Spikelet_s4"]],
    stage = "Step 15 annotated_list",
    object_name = "Spikelet_s4"
  )

  rm(annotated_list)
  gc()
} else {
  cat(
    "\n尚未找到 Step 15 最终列表，跳过 Step 15 检查：\n",
    STEP15_RDS,
    "\n",
    sep = ""
  )
}


# ============================================================
# 合并并保存检查结果
# ============================================================

result_table <- do.call(rbind, all_results)
row.names(result_table) <- NULL

output_csv <- file.path(
  OUT_DIR,
  "LOC_Os04g41640_across_steps.csv"
)

write.csv(
  result_table,
  output_csv,
  row.names = FALSE
)

cat("\n============================================================\n")
cat("最终检查结果\n")
cat("============================================================\n")
print(result_table)
cat("\n结果已保存：", output_csv, "\n")
