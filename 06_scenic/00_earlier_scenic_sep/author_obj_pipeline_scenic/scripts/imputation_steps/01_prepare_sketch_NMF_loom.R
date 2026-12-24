# ============================================================
# Step 23I.1：Sketch抽样和NMF表达填补
#
# 输入：8个器官的Seurat对象列表
# 输出：NMF填补矩阵、细胞注释和pySCENIC loom
# ============================================================

rm(list = ls())

library(Seurat)
library(Matrix)
library(RcppML)
library(SCopeLoomR)

set.seed(1)

# ============================================================
# 1. 参数
# ============================================================

ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"

INPUT_FILE <- file.path(
  ROOT,
  "results/analysis_2026/step14_merge_replicates_author_arc_raw/annotated_list.rds"
)

TF_FILE <- file.path(
  ROOT,
  "scenic/reference/Combined_CISBP310_PlantTFDBv5_rice/final/all_candidate_TF_list.txt"
)

OUT <- file.path(ROOT, "scenic/input_imputed_k50")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

N_CELLS <- 100              # 每个tissue × sample × cell_type最多选择100个细胞
MIN_CELLS_PER_GENE <- 10    # 基因至少在10个细胞中表达
NMF_K <- 50

# ============================================================
# 2. 合并8个器官的RNA counts和metadata
# ============================================================

seu.list <- readRDS(INPUT_FILE)

counts.list <- lapply(names(seu.list), function(organ) {
  counts <- LayerData(seu.list[[organ]], assay = "RNA", layer = "counts")
  colnames(counts) <- paste(organ, colnames(counts), sep = "_")
  counts
})

metadata.list <- lapply(names(seu.list), function(organ) {
  metadata <- seu.list[[organ]][[]]
  metadata$original_cell_id <- rownames(metadata)
  rownames(metadata) <- paste(organ, rownames(metadata), sep = "_")
  metadata
})

counts <- do.call(cbind, counts.list)
metadata <- do.call(rbind, metadata.list)

seu <- CreateSeuratObject(
  counts = counts,
  meta.data = metadata,
  min.cells = 0,
  min.features = 0
)

rm(seu.list, counts.list, metadata.list, counts, metadata)
gc()

# ============================================================
# 3. 按tissue × sample × cell_type分层抽样
#
# 小分组全部保留；大分组使用LeverageScore选择N_CELLS个细胞。
# ============================================================

group <- interaction(
  seu$tissue,
  seu$sample,
  seu$cell_type,
  drop = TRUE
)

cells.by.group <- split(Cells(seu), group)
rna.counts <- LayerData(seu, assay = "RNA", layer = "counts")

sketch.cells <- lapply(cells.by.group, function(cells) {
  if (length(cells) <= N_CELLS) return(cells)

  x <- CreateSeuratObject(counts = rna.counts[, cells, drop = FALSE])
  x <- NormalizeData(x, verbose = FALSE)
  x <- FindVariableFeatures(x, verbose = FALSE)
  x <- SketchData(
    x,
    ncells = N_CELLS,
    method = "LeverageScore",
    seed = 1,
    verbose = FALSE
  )

  Cells(x[["sketch"]])
})

sketch.cells <- unlist(sketch.cells, use.names = FALSE)

cat("全部细胞：", ncol(seu), "\n")
cat("Sketch细胞：", length(sketch.cells), "\n")

sketch.metadata <- seu[[]][
  sketch.cells,
  c("original_cell_id", "sample", "tissue", "cell_type"),
  drop = FALSE
]
sketch.metadata$cell_id <- rownames(sketch.metadata)

write.csv(
  sketch.metadata,
  file.path(OUT, "sketch_cell_metadata.csv"),
  row.names = FALSE
)

write.csv(
  as.data.frame(table(sketch.metadata$tissue, sketch.metadata$cell_type)),
  file.path(OUT, "sketch_cell_counts.csv"),
  row.names = FALSE
)

# ============================================================
# 4. 准备NMF输入矩阵
# ============================================================

seu <- NormalizeData(seu, assay = "RNA", verbose = FALSE)

expr.mat <- LayerData(seu, assay = "RNA", layer = "data")
expr.in.cells <- Matrix::rowSums(expr.mat > 0)

expr.mat <- expr.mat[
  expr.in.cells >= MIN_CELLS_PER_GENE,
  ,
  drop = FALSE
]

cat("NMF输入：", nrow(expr.mat), "个基因 ×", ncol(expr.mat), "个细胞\n")

TFs <- readLines(TF_FILE)
TFs <- intersect(TFs, rownames(expr.mat))
writeLines(TFs, file.path(OUT, "expressed_candidate_TFs.txt"))

# ============================================================
# 5. 使用全部细胞拟合NMF
# ============================================================

RcppML::setRcppMLthreads(5)

model <- RcppML::nmf(
  expr.mat,
  k = NMF_K,
  seed = 1,
  verbose = TRUE
)

saveRDS(model, file.path(OUT, "NMF_model_k50.rds"))

# ============================================================
# 6. 只重构被选中的Sketch细胞
#
# 模型使用全部细胞拟合，但只生成Sketch细胞的稠密矩阵。
# ============================================================

sketch.index <- match(sketch.cells, colnames(expr.mat))

imputed.mat <- model$w %*%
  diag(model$d) %*%
  model$h[, sketch.index, drop = FALSE]

rownames(imputed.mat) <- rownames(expr.mat)
colnames(imputed.mat) <- sketch.cells
imputed.mat <- round(imputed.mat, 2)

cat("填补矩阵：", nrow(imputed.mat), "个基因 ×",
    ncol(imputed.mat), "个Sketch细胞\n")

saveRDS(
  imputed.mat,
  file.path(OUT, "NMF_imputed_expression_k50.rds"),
  compress = FALSE
)

# ============================================================
# 7. 导出pySCENIC loom
#
# build_loom要求：行是基因，列是细胞，因此这里不转置。
# ============================================================

loom <- SCopeLoomR::build_loom(
  file.name = file.path(OUT, "sketch_NMF_k50_for_GRN.loom"),
  dgem = imputed.mat,
  default.embedding = NULL
)

loom$close()
rm(loom)
gc()

cat("\n完成，结果保存在：", OUT, "\n")

