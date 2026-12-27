# 第 26 步独立复检。只读第 25 步输入和第 26 步结果，不调用构建脚本。
# 复现分组，独立核对每个细胞归属，再对每列逐基因求和。完成后看末行 PASS  26。
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || !grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$", args[2]))
  stop("用法：Rscript --vanilla 03_expression/scripts/check_metacells.R 03_expression/single_cell/rice rice")
input <- args[1]
out <- file.path("03_expression/metacells", args[2])
suppressPackageStartupMessages(library(Matrix))

# 以文本读取编号，保留前导零。忽略第 25 步与聚合无关的附加列。
read_tsv <- function(folder, file, fields) {
  x <- read.delim(file.path(folder, file), colClasses = "character", check.names = FALSE,
                  na.strings = NULL, quote = "", comment.char = "", fill = FALSE)
  if (!nrow(x) || anyDuplicated(names(x)) || !all(fields %in% names(x)) ||
      any(vapply(x[fields], function(v) anyNA(v) || any(!nzchar(trimws(v))), logical(1))))
    stop(file, " 缺行、缺字段或字段异常。")
  x[fields]
}
key <- c("organ", "cell_type", "sample")
labels <- c(key, "replicate")
cell_fields <- c("cell_id", labels)
cells <- read_tsv(input, "cells.tsv", c(cell_fields, "total_umi", "n_genes"))
genes <- read_tsv(input, "genes.tsv", c("gene_id", "total_umi", "n_cells"))
links <- read_tsv(out, "cell_to_metacell.tsv", c(cell_fields, "metacell_id"))
meta <- read_tsv(out, "metacells.tsv", c("metacell_id", labels, "is_unknown_cell_type",
                                         "n_cells", "below_min", "total_umi", "n_genes"))
groups <- read_tsv(out, "group_summary.tsv", c(labels, "n_cells", "total_umi", "k_initial",
                                              "n_metacells", "small_merged"))
if (anyDuplicated(cells$cell_id) || anyDuplicated(genes$gene_id) || anyDuplicated(meta$metacell_id) ||
    !identical(cells[cell_fields], links[cell_fields]))
  stop("基因或细胞编号、成员顺序或标签不符。")
organs <- unique(cells$organ)
pc <- readRDS(file.path(input, "pca_by_organ.rds"))
if (!is.list(pc) || anyDuplicated(names(pc)) || !setequal(names(pc), organs)) stop("PCA 器官不符。")
for (o in organs) {
  z <- pc[[o]]
  if (!is.matrix(z) || !is.numeric(z) || ncol(z) < 20L || any(!is.finite(z[, 1:20])) ||
      !identical(rownames(z), cells$cell_id[cells$organ == o])) stop(o, " PCA 数据或行序不符。")
}

# 使用相同的 R 聚类参数，重分配小簇时直接计算各点到中心的平方距离。
replay <- function(x, k) {
  if (k == 1L) return(rep(1L, nrow(x)))
  set.seed(42)
  id <- stats::kmeans(x, k, iter.max = 100, nstart = 10, algorithm = "Hartigan-Wong")$cluster
  repeat {
    n <- tabulate(id, k)
    active <- which(n > 0L)
    if (length(active) == 1L || all(n[active] >= 10L)) break
    small <- active[which.min(n[active])]
    keep <- active[active != small]
    centers <- vapply(keep, function(j) colMeans(x[id == j, , drop = FALSE]), numeric(20))
    points <- which(id == small)
    id[points] <- vapply(points, function(i) {
      keep[which.min(colSums((centers - x[i, ])^2))]
    }, integer(1))
  }
  match(id, active[order(-n[active], active)])
}

# 从原始细胞表重建分组和编号，不依赖输出中的成员关系。
expected <- unique(cells[labels])
if (anyDuplicated(unique(cells[c("organ", "sample", "replicate")])[c("organ", "sample")]))
  stop("同一样本出现多个 replicate。")
ord <- with(expected, order(match(organ, organs), tolower(cell_type), cell_type, sample, method = "radix"))
expected <- expected[ord, , drop = FALSE]
rownames(expected) <- NULL
if (!identical(groups[labels], expected)) stop("分组表标签或顺序不符。")
ids <- vector("list", nrow(expected))
for (g in seq_len(nrow(expected))) {
  r <- expected[g, ]
  idx <- which(cells$organ == r$organ & cells$cell_type == r$cell_type & cells$sample == r$sample)
  k <- max(1L, as.integer(round(length(idx) / 30)))
  x <- pc[[r$organ]][cells$cell_id[idx], 1:20, drop = FALSE]
  cl <- replay(x, k)
  prefix <- paste(r$organ, r$cell_type, r$sample, sep = "__")
  ids[[g]] <- paste0(prefix, "__MC", sprintf("%03d", seq_len(max(cl))))
  if (!all(links$metacell_id[idx] == ids[[g]][cl])) stop(prefix, " 细胞归属与 PCA 重算不符。")
  actual <- c(length(idx), sum(as.numeric(cells$total_umi[idx])), k, max(cl), k - max(cl))
  fields <- c("n_cells", "total_umi", "k_initial", "n_metacells", "small_merged")
  if (!all(as.numeric(unlist(groups[g, fields])) == actual)) stop(prefix, " 分组统计不符。")
}
if (!identical(meta$metacell_id, unlist(ids, use.names = FALSE))) stop("metacell 编号或顺序不符。")
if (!all(meta$is_unknown_cell_type == as.character(grepl("unknown", meta$cell_type, ignore.case = TRUE))))
  stop("unknown 标记不符。")

read_counts <- function(folder, columns) {
  m <- readRDS(file.path(folder, "counts.rds"))
  if (!inherits(m, "dgCMatrix") || !identical(rownames(m), genes$gene_id) ||
      !identical(colnames(m), columns)) stop(folder, " 矩阵类型或行列标签不符。")
  validObject(m)
  if (any(!is.finite(m@x)) || any(m@x < 1) || any(m@x %% 1 != 0) || any(diff(m@p) == 0L))
    stop(folder, " 含无效计数或空列。")
  m
}
counts <- read_counts(input, cells$cell_id)
mc <- read_counts(out, meta$metacell_id)
if (!all(Matrix::colSums(counts) == as.numeric(cells$total_umi)) ||
    !all(diff(counts@p) == as.numeric(cells$n_genes)) ||
    !all(Matrix::rowSums(counts) == as.numeric(genes$total_umi)) ||
    !all(tabulate(counts@i + 1L, nrow(counts)) == as.numeric(genes$n_cells)))
  stop("第 25 步计数与细胞或基因表不符。")

# dgCMatrix 按列存非零项。p 是列边界，i 是行号，两者从 0 开始，x 是计数。
# 已检查每列非空且索引合法。只读取成员列的非零项，避免反复切片整张大矩阵。
sum_columns <- function(m, columns) {
  total <- numeric(nrow(m))
  for (j in columns) {
    pos <- seq.int(m@p[j] + 1L, m@p[j + 1L])
    row <- m@i[pos] + 1L
    total[row] <- total[row] + m@x[pos]
  }
  total
}

# 每列单独复算全部基因，包含应当为零的位置。
members <- split(seq_len(nrow(cells)), factor(links$metacell_id, levels = meta$metacell_id))
for (j in seq_along(members)) {
  idx <- members[[j]]
  id <- meta$metacell_id[j]
  if (!length(idx) || !all(vapply(labels, function(f) all(cells[[f]][idx] == meta[[f]][j]), logical(1))))
    stop(id, " 成员缺失或标签不符。")
  sums <- sum_columns(counts, idx)
  if (!all(sums == sum_columns(mc, j))) stop(id, " 基因计数不符。")
  if (length(idx) != as.numeric(meta$n_cells[j]) || as.character(length(idx) < 10) != meta$below_min[j] ||
      sum(sums) != as.numeric(meta$total_umi[j]) || sum(sums > 0) != as.numeric(meta$n_genes[j]))
    stop(id, " 细胞数、大小标记、UMI 或检出基因数不符。")
}
cat("PASS  26  cells", nrow(cells), " groups", nrow(groups), " metacells", ncol(mc),
    " genes", nrow(mc), " UMI", format(sum(mc@x), scientific = FALSE),
    " size", min(lengths(members)), median(lengths(members)), max(lengths(members)), "\n")
