# 第 43 步。对全部成员计算整体表达相关性，单列可排序的非自身边。
source("06_downstream/scripts/io.R")
source("06_downstream/scripts/expression_io.R")
args <- commandArgs(TRUE)
if (length(args) != 5L) stop("用法：43_correlations.R expression.loom auc.csv metacells.tsv tf_target.tsv 输出目录")
out <- args[5]
require_new(out)
a <- read_activity(args[2], args[3])$auc
pairs <- read.delim(args[4], quote = "", check.names = FALSE)
x <- read_expression(args[1], c(pairs$TF, pairs$target))
stopifnot(identical(rownames(x), rownames(a)), setequal(pairs$regulon, colnames(a)),
          !anyDuplicated(pairs[c("TF", "target")]))
constant <- colnames(a)[apply(a, 2, sd) == 0]
values <- parallel::mclapply(seq_len(nrow(pairs)), function(i)
  cor_pair(x[, pairs$TF[i]], x[, pairs$target[i]], 10L), mc.cores = 4)
if (!all(vapply(values, is.numeric, logical(1)))) stop("相关性计算失败。")
tab <- cbind(pairs, constant_activity = pairs$regulon %in% constant, do.call(rbind, values))
ranked <- subset(tab, is_self == 0 & !constant_activity & is.finite(pearson) & is.finite(spearman))
ranked <- ranked[order(-ranked$pearson, ranked$TF, ranked$target), ]
save_result(out, function(d) {
  write_tsv(tab, file.path(d, "correlations.tsv"))
  write_tsv(ranked, file.path(d, "ranked.tsv"))
})
cat("成员", nrow(tab), "，可排名的非自身边", nrow(ranked), "。请结合器官分组解读。\n")
