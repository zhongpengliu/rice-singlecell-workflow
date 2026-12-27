# 第 25 步只读复检。输入为原始 Seurat 列表 RDS 和运行名，不调用处理脚本。
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || !grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$", args[2]))
  stop("用法：Rscript --vanilla 03_expression/scripts/check_expression.R 输入.rds 运行名")
out <- file.path("03_expression/single_cell", args[2])
suppressPackageStartupMessages({
  library(Matrix)
  library(SeuratObject)
})

# 逐列按文本读入，避免把 01 之类的样本名改成数字。
read_table <- function(name, columns) {
  d <- read.delim(file.path(out, name), quote = "", comment.char = "", colClasses = "character",
                  na.strings = NULL, check.names = FALSE, fill = FALSE)
  if (!identical(names(d), strsplit(columns, " ", fixed = TRUE)[[1]])) stop(name, " 列名或顺序错误。")
  d
}
same <- function(actual, expected, field) {
  if (!identical(unname(actual), unname(expected))) stop(field, " 不一致。")
}
same_number <- function(text, values, field) {
  if (length(text) != length(values) || any(!grepl("^[0-9]+$", text)) ||
      !all(as.numeric(text) == values)) stop(field, " 数值不符。")
}

cells <- read_table("cells.tsv", "cell_id organ sample cell_type replicate barcode author_cell_id author_sample total_umi n_genes")
genes <- read_table("genes.tsv", "gene_id source_id id_status planttfdb annotated_tf experimental_tf n_cells total_umi")
samples <- read_table("sample_summary.tsv", "organ sample n_cells n_cell_types total_umi nonzero")
counts <- readRDS(file.path(out, "counts.rds"))
if (!inherits(counts, "dgCMatrix")) stop("counts.rds 应为 dgCMatrix。")
invisible(validObject(counts))
if (!nrow(counts) || !ncol(counts) || anyDuplicated(cells$cell_id) ||
    anyDuplicated(genes$source_id) || anyDuplicated(genes$gene_id)) stop("空矩阵或重复编号。")
same(rownames(counts), genes$gene_id, "矩阵行与 genes.tsv")
same(colnames(counts), cells$cell_id, "矩阵列与 cells.tsv")

# 从参考表反向生成允许的别名，不套用处理脚本的正向替换。
ref <- read.delim("02_database/gene_annotation/genes.tsv", quote = "", comment.char = "")$gene_id
loc <- grep("^LOC_Os[0-9]{2}g[0-9]{5}$", ref, value = TRUE)
index <- match(genes$source_id, sub("_", "-", loc, fixed = TRUE))
exact <- genes$source_id %in% ref
restore <- !exact & !is.na(index)
expected <- genes$source_id
expected[restore] <- loc[index[restore]]
status <- rep("unmatched", nrow(genes))
status[restore] <- "restored"
status[exact] <- "exact"
if (!any(exact | restore) || anyDuplicated(ref)) stop("MSU7 参考表异常或无匹配。")
same(genes$gene_id, expected, "MSU7 编号")
same(genes$id_status, status, "编号处理方式")
plant <- readLines("02_database/tf_mapping/planttfdb_tfs.txt")
main <- readLines("02_database/database_validation/annotated_tfs.txt")
lab <- readLines("02_database/database_validation/experimental_tfs.txt")
if (length(ref) != 55986L || length(plant) != 1862L || length(main) != 771L || length(lab) != 28L ||
    anyDuplicated(plant) || anyDuplicated(main) || anyDuplicated(lab) ||
    !all(c(plant, main) %in% ref) || !all(lab %in% main)) stop("TF 名单不一致。")
same_number(genes$planttfdb, expected %in% plant, "PlantTFDB")
same_number(genes$annotated_tf, expected %in% main, "主表 TF")
same_number(genes$experimental_tf, expected %in% lab, "实验来源 TF")

# 依原对象的列顺序分块。对每个稀疏列比对边界、非零位置和计数，覆盖矩阵中的零值。
objects <- readRDS(args[1])
if (!is.list(objects) || !length(objects) || is.null(names(objects)) ||
    anyDuplicated(names(objects)) || any(!nzchar(names(objects)))) stop("原始对象列表异常。")
pca_file <- file.path(out, "pca_by_organ.rds")
pca <- if (file.exists(pca_file)) readRDS(pca_file) else list()
has_pca <- names(objects)[vapply(objects, function(x) "pca" %in% Reductions(x), logical(1))]
if (length(has_pca)) {
  same(names(pca), has_pca, "有 PCA 的器官")
} else if (file.exists(pca_file)) stop("输入无 PCA，多出 PCA 文件。")
offset <- 0L
detection <- umi <- numeric(nrow(counts))
for (organ in names(objects)) {
  obj <- objects[[organ]]
  available <- Layers(obj[["RNA"]], search = NA)
  if (!identical(grep("^counts($|\\.)", available, value = TRUE), "counts"))
    stop(organ, " 缺少唯一的 RNA counts 层。")
  raw <- drop0(GetAssayData(obj, assay = "RNA", layer = "counts"))
  if (!inherits(raw, "dgCMatrix") || !ncol(raw) || any(!is.finite(raw@x)) ||
      any(raw@x <= 0) || any(raw@x != round(raw@x)) || any(diff(raw@p) == 0L))
    stop(organ, " 原始计数异常。")
  ix <- offset + seq_len(ncol(raw))
  clean <- counts[, ix, drop = FALSE]
  same(rownames(raw), genes$source_id, paste(organ, "原始基因名"))
  same(colnames(raw), colnames(clean), paste(organ, "细胞顺序"))
  same(raw@p, clean@p, paste(organ, "每列非零数"))
  same(raw@i, clean@i, paste(organ, "非零位置"))
  same(raw@x, clean@x, paste(organ, "UMI"))
  md <- obj[[]]
  same(rownames(md), colnames(raw), paste(organ, "元数据行名"))
  same(colnames(obj), colnames(raw), paste(organ, "对象列名"))
  if ("analysis_group" %in% names(md))
    same(as.character(md$analysis_group), cells$organ[ix], paste(organ, "analysis_group"))
  if ("nCount_RNA" %in% names(md))
    same_number(cells$total_umi[ix], md$nCount_RNA, paste(organ, "nCount_RNA"))
  if ("nFeature_RNA" %in% names(md))
    same_number(cells$n_genes[ix], md$nFeature_RNA, paste(organ, "nFeature_RNA"))
  same(cells$organ[ix], rep(organ, ncol(raw)), paste(organ, "器官"))
  if (!all(c("sample", "cell_type") %in% names(md))) stop(organ, " 缺少样本或细胞类型。")
  for (field in c("sample", "cell_type", "replicate", "barcode", "author_cell_id", "author_sample")) {
    original <- if (field %in% names(md)) as.character(md[[field]]) else rep(".", length(ix))
    same(cells[[field]][ix], original, paste(organ, field))
  }
  if (organ %in% has_pca) {
    pc <- Embeddings(obj[["pca"]])
    if (!identical(pc, pca[[organ]]) || !identical(rownames(pc), colnames(raw)) || any(!is.finite(pc)))
      stop(organ, " PCA 坐标或行序不符。")
  }
  same_number(cells$total_umi[ix], Matrix::colSums(raw), paste(organ, "每细胞 UMI"))
  same_number(cells$n_genes[ix], Matrix::colSums(raw > 0), paste(organ, "每细胞检出基因"))
  detection <- detection + Matrix::rowSums(raw > 0)
  umi <- umi + Matrix::rowSums(raw)
  offset <- offset + ncol(raw)
  cat(organ, ncol(raw), "个细胞的原始计数与元数据一致。\n")
}
if (offset != ncol(counts)) stop("总细胞数不符。")
same_number(genes$n_cells, detection, "每个基因的检出细胞数")
same_number(genes$total_umi, umi, "每个基因的 UMI")

# 独立重算每个器官、样本的汇总，保留它们在原始细胞表中的出现顺序。
groups <- unique(cells[c("organ", "sample")])
same(samples$organ, groups$organ, "汇总器官")
same(samples$sample, groups$sample, "汇总样本")
for (i in seq_len(nrow(groups))) {
  take <- cells$organ == groups$organ[i] & cells$sample == groups$sample[i]
  total <- c(sum(take), length(unique(cells$cell_type[take])),
             sum(as.numeric(cells$total_umi[take])), sum(as.numeric(cells$n_genes[take])))
  same_number(unlist(samples[i, 3:6]), total, paste(groups$sample[i], "汇总"))
}
expressed <- expected[detection > 0]
cat("检出基因", length(expressed), "，其中主表 TF", sum(expressed %in% main),
    "，实验来源 TF", sum(expressed %in% lab), "。未匹配基因", sum(status == "unmatched"), "。\n")
cat("PASS  25 ", nrow(counts), "个基因 ×", ncol(counts), "个细胞，",
    length(objects), "个器官，", nrow(groups), "个器官与样本组合。结果目录", out, "\n")
