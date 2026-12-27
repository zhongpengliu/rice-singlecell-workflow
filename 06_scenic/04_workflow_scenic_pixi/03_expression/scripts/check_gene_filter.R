# 第 27 步独立复检。与处理命令使用相同四个参数，只读输入和结果。
# 按非零位置重建检出次数，用整数判断阈值，再逐列验证每个保留的 UMI。
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L || !grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$", args[4]))
  stop("用法：Rscript --vanilla 03_expression/scripts/check_gene_filter.R 输入目录 genes.tsv 排名库.feather 运行名")
out <- file.path("03_expression/gene_filter", args[4])
suppressPackageStartupMessages(library(Matrix))

read_tsv <- function(path) {
  x <- read.delim(path, quote = "", comment.char = "", check.names = FALSE, fill = FALSE,
                  colClasses = "character", na.strings = NULL)
  if (!nrow(x) || anyDuplicated(names(x)) || anyNA(x) ||
      any(vapply(x, function(v) any(!nzchar(trimws(v))), logical(1)))) stop(path, " 表结构或内容异常。")
  x
}
check_table <- function(file, expected) {
  x <- read_tsv(file.path(out, file))
  if (!identical(names(x), names(expected)) || nrow(x) != nrow(expected))
    stop(file, " 行数、列名或列顺序不符。")
  for (f in names(expected)) {
    want <- expected[[f]]
    # 比例按表中六位小数的十进制值比较，整数、编号和逻辑判断仍精确匹配。
    if (f %in% c("frac_metacells", "max_frac_in_group", "frac_umi_kept"))
      want <- as.numeric(sprintf("%.6f", want))
    ok <- if (is.numeric(want)) as.numeric(x[[f]]) == want else x[[f]] == as.character(want)
    if (!isTRUE(all(ok))) stop(file, " 的 ", f, " 列在第 ", which(is.na(ok) | !ok)[1], " 行不符。")
  }
}

g <- read_tsv(args[2])
meta <- read_tsv(file.path(args[1], "metacells.tsv"))
src <- readRDS(file.path(args[1], "counts.rds"))
if (!inherits(src, "dgCMatrix") || anyDuplicated(g$gene_id) || anyDuplicated(g$source_id) ||
    anyDuplicated(meta$metacell_id) || !identical(rownames(src), g$gene_id) ||
    !identical(colnames(src), meta$metacell_id)) stop("输入行列编号或顺序不符。")
invisible(validObject(src))
if (any(!is.finite(src@x)) || any(src@x < 1) || any(src@x %% 1 != 0) || any(diff(src@p) == 0L) ||
    !all(Matrix::rowSums(src) == as.numeric(g$total_umi)) ||
    !all(Matrix::colSums(src) == as.numeric(meta$total_umi)) ||
    !all(diff(src@p) == as.numeric(meta$n_genes))) stop("原始计数或输入统计不符。")

# 独立读取正式库，对照实际基因列。排名数值不作为表达量。
if (!grepl("\\.genes_vs_motifs\\.rankings\\.feather$", args[3])) stop("排名库文件名不符。")
db <- arrow::read_feather(args[3])
if (ncol(db) < 2L || !nrow(db) || anyDuplicated(names(db)) || any(!nzchar(trimws(names(db)))) ||
    !"motifs" %in% names(db) || anyNA(db$motifs) || anyDuplicated(db$motifs) || any(!nzchar(db$motifs)))
  stop("排名库列或 motif 编号异常。")
in_db <- g$gene_id %in% setdiff(names(db), "motifs")

# 每个正计数位置记为 1。矩阵乘法一次统计每个基因在每个组的检出次数。
labels <- paste(meta$organ, meta$cell_type, sep = "__")
keys <- sort(unique(labels))
if (length(keys) != nrow(unique(meta[c("organ", "cell_type")]))) stop("分组名称有歧义。")
index <- match(labels, keys)
sizes <- tabulate(index, length(keys))
eligible <- sizes >= 3L
detected <- tabulate(src@i + 1L, nrow(src))
global_ok <- detected >= ceiling(ncol(src) / 100)
binary <- src
binary@x[] <- 1
membership <- sparseMatrix(i = seq_along(index), j = index, x = 1)
hits <- as.matrix(binary %*% membership)
if (!all(rowSums(hits) == detected)) stop("分组检出数汇总不一致。")
passes <- sweep(hits * 2, 2, sizes, ">=")
passes[, !eligible] <- FALSE
group_ok <- rowSums(passes) > 0
keep <- in_db & (global_ok | group_ok)
if (!any(keep)) stop("没有基因符合过滤条件。")

# 比例仅用于复核报告。并列时按与原流程相同的组序取第一个。
rates <- sweep(hits, 2, sizes, "/")
rates[, !eligible] <- 0
which_best <- max.col(rates, ties.method = "first")
max_rate <- rates[cbind(seq_len(nrow(src)), which_best)]
best <- ifelse(max_rate == 0, "NA", keys[which_best])
reason <- rep("below_cutoffs", nrow(src))
reason[detected == 0] <- "undetected"
reason[global_ok] <- "global_only"
reason[group_ok] <- "group_only"
reason[global_ok & group_ok] <- "both"
reason[!in_db] <- "outside_rankings"
audit <- data.frame(gene_id = g$gene_id, source_id = g$source_id, in_rankings = in_db,
                    n_metacells_detected = detected, frac_metacells = round(detected / ncol(src), 6),
                    max_frac_in_group = round(max_rate, 6), best_group = best,
                    pass_global = global_ok, pass_group = group_ok, keep, reason,
                    planttfdb = g$planttfdb, annotated_tf = g$annotated_tf, experimental_tf = g$experimental_tf)
check_table("gene_filter.tsv", audit)
groups <- meta[match(keys, labels), c("organ", "cell_type")]
groups$n_metacells <- sizes
groups$eligible <- eligible
groups$n_passing <- colSums(passes & in_db)
groups$n_extra <- colSums(passes & in_db & !global_ok)
check_table("group_summary.tsv", groups)

# 直接沿原稀疏矩阵逐列核对。p 是列边界，i 是从 0 开始的行号，x 是计数。
z <- readRDS(file.path(out, "counts.rds"))
if (!inherits(z, "dgCMatrix") || !identical(rownames(z), g$gene_id[keep]) ||
    !identical(colnames(z), meta$metacell_id)) stop("结果矩阵行列标签或顺序不符。")
invisible(validObject(z))
# 行名已单独核对。稀疏矩阵的 i 槽只存无名称的整数行号。
new_row <- cumsum(unname(keep)) - 1L
for (j in seq_len(ncol(src))) {
  old <- src@p[j] + seq_len(src@p[j + 1L] - src@p[j])
  pos <- old[keep[src@i[old] + 1L]]
  now <- z@p[j] + seq_len(z@p[j + 1L] - z@p[j])
  if (!identical(z@i[now], new_row[src@i[pos] + 1L]) || !identical(z@x[now], src@x[pos]))
    stop(meta$metacell_id[j], " 的基因位置或原始 UMI 不符。")
}
summary <- meta[c("metacell_id", "organ", "cell_type", "sample", "replicate",
                  "is_unknown_cell_type", "n_cells", "below_min")]
summary$total_umi_all <- as.numeric(Matrix::colSums(src))
summary$n_genes_all <- diff(src@p)
summary$total_umi_kept <- as.numeric(Matrix::colSums(z))
summary$n_genes_kept <- diff(z@p)
summary$frac_umi_kept <- round(summary$total_umi_kept / summary$total_umi_all, 6)
check_table("metacells.tsv", summary)
cat("PASS  27  genes", nrow(z), " metacells", ncol(z), " groups", length(keys),
    " global", sum(global_ok & in_db), " extra", sum(keep & !global_ok),
    " UMI", format(sum(z@x), scientific = FALSE), "\n")
