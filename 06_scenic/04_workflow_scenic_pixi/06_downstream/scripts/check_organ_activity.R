# 第 35 步。用分组求和和样本标准差公式独立复检均值、入图名单及 Z 分数。
source("06_downstream/scripts/io.R")
args <- commandArgs(TRUE)
if (length(args) != 3L) stop("用法：check_organ_activity.R auc.csv metacells.tsv 输出目录")
dat <- read_activity(args[1], args[2])
out <- args[3]
g <- dat$meta$organ
m <- t(rowsum(dat$auc, g, reorder = TRUE) / as.numeric(table(g)))
counts <- read_labels(file.path(out, "organ_counts.tsv"))
stopifnot(identical(counts$organ, levels(g)), all(as.integer(counts$n_metacells) == tabulate(g)))
actual <- read_matrix(file.path(out, "organ_mean.tsv"))
stopifnot(identical(dimnames(m), dimnames(actual)), max(abs(m - actual)) < 1e-12)

# 按原 AUC 逐个 regulon 计算组均值来确认并列的顺序，避免累加误差把相同值拆开。
x <- t(vapply(seq_len(ncol(dat$auc)), function(i)
  vapply(levels(g), function(k) mean(dat$auc[g == k, i]), numeric(1)), numeric(nlevels(g))))
dimnames(x) <- dimnames(m)
dev <- apply(x, 1, sd)
chosen <- head(names(dev)[order(-dev, names(dev))][sort(dev, decreasing = TRUE) > 0], 30)
z <- read_matrix(file.path(out, "top_z.tsv"))
centered <- m[chosen, , drop = FALSE] - rowMeans(m[chosen, , drop = FALSE])
scaled <- centered / sqrt(rowSums(centered^2) / (ncol(m) - 1))
stopifnot(identical(dimnames(z), dimnames(scaled)), max(abs(z - scaled)) < 1e-9)
check_plots(out, c("organ_mean", "organ_z", "organ_boxplots"))
cat("PASS  35  organs", ncol(m), " regulons", nrow(m), " displayed", nrow(z), "\n")
