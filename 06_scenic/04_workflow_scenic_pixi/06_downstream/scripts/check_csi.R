# 第 40 步。用最小秩减一来统计严格小于给定值的个数，独立核算 CSI。
source("06_downstream/scripts/io.R")
args <- commandArgs(TRUE)
if (length(args) != 3L) stop("用法：check_csi.R auc.csv metacells.tsv 输出目录")
d <- args[3]
a <- read_activity(args[1], args[2])$auc
valid <- apply(a, 2, function(x) length(unique(x)) > 1)
p <- read_matrix(file.path(d, "pearson.tsv"))
s <- read_matrix(file.path(d, "csi.tsv"))
for (m in list(p, s)) {
  stopifnot(identical(dimnames(m), list(colnames(a), colnames(a))),
            all(is.na(m[!valid, ])), all(is.na(m[, !valid])), all(is.finite(m[valid, valid])))
}
x <- a[, valid, drop = FALSE]
corr <- cor(x)
stopifnot(max(abs(crossprod(scale(x)) / (nrow(x) - 1) - p[valid, valid])) < 1e-10)
n <- ncol(x)
less <- t(apply(corr, 1, rank, ties.method = "min")) - 1
expected <- (less + t(less)) / (2 * (n - 2))
diag(expected) <- diag(less) / (n - 1)
stopifnot(max(abs(s[valid, valid] - expected)) < 1e-12)

tree <- readRDS(file.path(d, "tree.rds"))
ref <- hclust(dist(1 - expected), method = "complete")
table <- read.delim(file.path(d, "heights.tsv"))
stopifnot(identical(tree$labels, colnames(x)), identical(tree$method, "complete"),
          identical(tree$merge, ref$merge), identical(tree$order, ref$order),
          identical(ref$labels[ref$order], readLines(file.path(d, "leaf_order.txt"))),
          identical(table$merge_step, seq_len(n - 1)), max(abs(table$height - ref$height)) < 1e-10,
          max(abs(tree$height - ref$height)) < 1e-10)
check_plots(d, "csi")
cat("PASS  40  tree", n, " constant", sum(!valid), " max_height", max(ref$height), "\n")
