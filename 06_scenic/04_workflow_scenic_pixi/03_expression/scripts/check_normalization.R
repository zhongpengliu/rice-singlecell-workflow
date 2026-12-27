# 第 28 步独立复检。只读第 26、27 步输入和第 28 步结果，不调用处理脚本。
# 按原始矩阵逐列重算，核对行列、稀疏位置、全部表达值及反推的 UMI。
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L || !grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$", args[3]))
  stop("用法：Rscript --vanilla 03_expression/scripts/check_normalization.R 第26步目录 第27步目录 运行名")
out <- file.path("03_expression/normalized", args[3])
suppressPackageStartupMessages(library(Matrix))

read_table <- function(path, fields) {
  x <- read.delim(path, colClasses = "character", na.strings = NULL, check.names = FALSE,
                  quote = "", comment.char = "", fill = FALSE)
  if (!nrow(x) || anyDuplicated(names(x)) || !all(fields %in% names(x)) ||
      any(vapply(x[fields], function(v) anyNA(v) || any(!nzchar(trimws(v))), logical(1))))
    stop(path, " 缺行、缺列或有异常值。")
  x[fields]
}
labels <- c("metacell_id", "organ", "cell_type", "sample", "replicate", "n_cells")
a <- read_table(file.path(args[1], "metacells.tsv"), c(labels, "total_umi", "n_genes"))
b <- read_table(file.path(args[2], "metacells.tsv"),
                c(labels, "total_umi_all", "total_umi_kept", "n_genes_all", "n_genes_kept"))
g <- read_table(file.path(args[2], "gene_filter.tsv"), c("gene_id", "keep"))
info <- read_table(file.path(out, "normalization.tsv"),
                   c(labels, "total_umi_all", "total_umi_kept", "n_genes_kept", "cp10k_factor", "cp10k_sum"))
if (anyDuplicated(a$metacell_id) || !identical(a[labels], b[labels]) ||
    !identical(a[labels], info[labels])) stop("metacell 编号、顺序或标签不符。")
if (anyDuplicated(g$gene_id) || !all(g$keep %in% c("TRUE", "FALSE")) ||
    !any(g$keep == "TRUE")) stop("基因编号或 keep 标记不符。")
keep <- g$keep == "TRUE"

read_matrix <- function(path, ids) {
  m <- readRDS(path)
  if (!inherits(m, "dgCMatrix") || !identical(rownames(m), ids) ||
      !identical(colnames(m), a$metacell_id)) stop(path, " 矩阵类型或行列标签不符。")
  validObject(m)
  if (any(!is.finite(m@x)) || any(m@x <= 0)) stop(path, " 稀疏非零项必须为有限正数。")
  m
}
raw <- read_matrix(file.path(args[1], "counts.rds"), g$gene_id)
filtered <- read_matrix(file.path(args[2], "counts.rds"), g$gene_id[keep])
z <- read_matrix(file.path(out, "log1p_cp10k.rds"), g$gene_id[keep])
if (any(raw@x %% 1 != 0) || any(filtered@x %% 1 != 0)) stop("上游输入必须为整数计数。")
if (!identical(z@p, filtered@p) || !identical(z@i, filtered@i)) stop("归一化改变了非零位置。")

# dgCMatrix 的 p 是列边界，i 为从 0 开始的行号。空列的 seq_len(0) 返回空向量。
positions <- function(m, j) m@p[j] + seq_len(m@p[j + 1L] - m@p[j])
new_row <- cumsum(keep) - 1L
max_diff <- 0
max_umi_diff <- 0
for (j in seq_len(ncol(raw))) {
  id <- a$metacell_id[j]
  full <- positions(raw, j)
  total <- sum(raw@x[full])
  if (total <= 0 || !is.finite(total)) stop(id, " 过滤前总 UMI 异常。")
  take <- full[keep[raw@i[full] + 1L]]
  pos <- positions(filtered, j)
  values <- raw@x[take]
  if (!identical(new_row[raw@i[take] + 1L], filtered@i[pos]) ||
      !identical(values, filtered@x[pos])) stop(id, " 保留基因的位置或计数不符。")

  # 独立计算本列期望值，并从结果反推原始 UMI。隐式零由稀疏位置检查覆盖。
  expected <- log1p(10000 * values / total)
  observed <- z@x[pos]
  diff_log <- max(0, abs(observed - expected))
  diff_umi <- max(0, abs(expm1(observed) * total / 10000 - values))
  if (diff_log > 1e-12 || diff_umi > 1e-8)
    stop(id, " 归一化值或反推计数不符，请核对分母、缩放和对数。")
  max_diff <- max(max_diff, diff_log)
  max_umi_diff <- max(max_umi_diff, diff_umi)

  # 全基因分母、保留 UMI、检出数必须完全相同。系数和 CP10K 列和允许浮点舍入。
  kept <- sum(values)
  factor_j <- 10000 / total
  ok <- all(as.numeric(c(a$total_umi[j], b$total_umi_all[j], info$total_umi_all[j])) == total) &&
    all(as.numeric(c(a$n_genes[j], b$n_genes_all[j])) == length(full)) &&
    all(as.numeric(c(b$total_umi_kept[j], info$total_umi_kept[j])) == kept) &&
    all(as.numeric(c(b$n_genes_kept[j], info$n_genes_kept[j])) == length(take)) &&
    abs(as.numeric(info$cp10k_factor[j]) - factor_j) <= 1e-12 * max(1, factor_j) &&
    abs(as.numeric(info$cp10k_sum[j]) - 10000 * kept / total) <= 1e-7
  if (!isTRUE(ok)) stop(id, " 列统计、分母或缩放系数不符。")
}
cat("最大表达值绝对误差", max_diff, "，反推 UMI 最大绝对误差", max_umi_diff, "\n")
cat("PASS  28  genes", nrow(z), " metacells", ncol(z), " nonzero", length(z@x),
    " zero_columns", sum(diff(z@p) == 0L), "\n")
