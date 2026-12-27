# 第 28 步。三个参数依次为第 26 步目录、第 27 步目录、输出运行名。
# 全基因 UMI 作分母，保留基因作输出。完成后看 normalization.tsv，再单独复检。
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L || !grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$", args[3]))
  stop("用法：Rscript --vanilla 03_expression/scripts/28_normalize_metacells.R 第26步目录 第27步目录 运行名")
out <- file.path("03_expression/normalized", args[3])
if (file.exists(out) || !is.na(Sys.readlink(out))) stop(out, " 已存在，请复检或换运行名。")

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
})
setDTthreads(1)
scale_factor <- 10000

# 文本编号按原样读入。两个输入必须是同一批次且均通过上游复检。
read_fields <- function(path, fields) {
  x <- fread(path, sep = "\t", quote = "", na.strings = NULL, strip.white = FALSE,
             colClasses = "character")
  if (!nrow(x) || anyDuplicated(names(x)) || !all(fields %in% names(x)))
    stop(path, " 缺行、缺列或列名重复。")
  x <- x[, ..fields]
  if (anyNA(x) || any(vapply(x, function(v) any(!nzchar(trimws(v))), logical(1))))
    stop(path, " 存在缺失或空值。")
  x
}
labels <- c("metacell_id", "organ", "cell_type", "sample", "replicate", "n_cells")
before <- read_fields(file.path(args[1], "metacells.tsv"), c(labels, "total_umi", "n_genes"))
after <- read_fields(file.path(args[2], "metacells.tsv"),
                     c(labels, "total_umi_all", "total_umi_kept", "n_genes_all", "n_genes_kept"))
genes <- read_fields(file.path(args[2], "gene_filter.tsv"), c("gene_id", "keep"))
if (anyDuplicated(before$metacell_id) || !identical(before[, ..labels], after[, ..labels]))
  stop("第 26、27 步的 metacell 编号、顺序或标签不一致。")
if (anyDuplicated(genes$gene_id) || !all(genes$keep %in% c("TRUE", "FALSE")) ||
    !any(genes$keep == "TRUE")) stop("请检查 gene_filter.tsv 中的编号和 keep 标记。")
keep <- genes$keep == "TRUE"

read_counts <- function(folder, rows) {
  x <- readRDS(file.path(folder, "counts.rds"))
  if (!inherits(x, "dgCMatrix") || !identical(rownames(x), rows) ||
      !identical(colnames(x), before$metacell_id)) stop(folder, " 矩阵类型、行列编号或顺序异常。")
  validObject(x)
  if (any(!is.finite(x@x)) || any(x@x <= 0) || any(x@x != floor(x@x)))
    stop(folder, " 需要未归一化的原始 UMI，非零项必须是正整数。")
  x
}
all_counts <- read_counts(args[1], genes$gene_id)
counts <- read_counts(args[2], genes$gene_id[keep])

# 从第 26 步重算每列的全基因分母，同时核对第 27 步保存的计数和标记。
lib <- as.numeric(Matrix::colSums(all_counts))
kept <- as.numeric(Matrix::colSums(counts))
if (any(!is.finite(lib)) || any(lib <= 0)) stop("过滤前存在总 UMI 为零或异常的列。")
if (!all(lib == as.numeric(before$total_umi)) || !all(lib == as.numeric(after$total_umi_all)) ||
    !all(kept == as.numeric(after$total_umi_kept)) ||
    !all(diff(all_counts@p) == as.numeric(before$n_genes)) ||
    !all(diff(all_counts@p) == as.numeric(after$n_genes_all)) ||
    !all(diff(counts@p) == as.numeric(after$n_genes_kept)))
  stop("矩阵与第 26、27 步的 UMI 或检出基因数不符。")
subset_counts <- all_counts[keep, , drop = FALSE]
if (!identical(subset_counts@p, counts@p) || !identical(subset_counts@i, counts@i) ||
    !identical(subset_counts@x, counts@x)) stop("第 27 步计数与第 26 步的保留行不符。")
if (any(kept == 0)) warning("存在过滤后全零的列，已按原顺序保留，请检查 normalization.tsv。")

# 固定分母后，只需给保留的行乘以 10000 / 全基因 UMI，再取自然对数 log(1+x)。
factor_per_column <- scale_factor / lib
expr <- counts %*% Diagonal(x = factor_per_column)
dimnames(expr) <- dimnames(counts)
column_sums <- as.numeric(Matrix::colSums(expr))
expr@x <- log1p(expr@x)
if (any(!is.finite(expr@x)) || any(expr@x <= 0)) stop("归一化后出现异常值。")

info <- after[, ..labels]
info[, total_umi_all := lib]
info[, total_umi_kept := kept]
info[, n_genes_kept := diff(counts@p)]
info[, cp10k_factor := factor_per_column]
info[, cp10k_sum := column_sums]

# 两份文件都成功后一起发布。并发运行时也不能覆盖其他结果。
save_result <- function() {
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(".normalize-", tmpdir = dirname(out))
  if (!dir.create(tmp)) stop("无法创建临时输出目录。")
  on.exit(if (dir.exists(tmp)) unlink(tmp, recursive = TRUE))
  saveRDS(expr, file.path(tmp, "log1p_cp10k.rds"))
  fwrite(info, file.path(tmp, "normalization.tsv"), sep = "\t", quote = FALSE)
  if (system2("mv", c("-nT", "--", shQuote(tmp), shQuote(out))) != 0L || dir.exists(tmp))
    stop("输出已存在或移动失败，未覆盖已有结果。")
}
save_result()
cat("已保存 log1p(CP10K)，", nrow(expr), "个基因 ×", ncol(expr), "个 metacell，",
    length(expr@x), "个非零值。请查看", out, "中的 normalization.tsv，再单独运行 check_normalization.R。\n")
