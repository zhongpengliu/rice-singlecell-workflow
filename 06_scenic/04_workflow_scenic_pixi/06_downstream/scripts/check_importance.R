# 第 42 步。用 data.table 的两列连接独立重建重要性，核对所有成员与每个 TF 的统计。
source("06_downstream/scripts/io.R")
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(TRUE)
if (length(args) != 3L) stop("用法：check_importance.R 第34步目录 adjacencies.tsv 输出目录")
setDTthreads(2)
x <- fread(file.path(args[1], "members.tsv"))
grn <- fread(args[2], select = c("TF", "target", "importance"))
actual <- fread(file.path(args[3], "tf_target.tsv"), na.strings = "NA")
stopifnot(identical(names(grn), c("TF", "target", "importance")),
          identical(names(actual), c(names(x), "importance", "in_gmt")),
          isTRUE(all.equal(x, actual[, names(x), with = FALSE], tolerance = 1e-12)), !anyDuplicated(x, by = c("TF", "target")))
weights <- grn[x, on = .(TF, target), importance]
self <- x$TF == x$target
stopifnot(length(weights) == nrow(x), identical(is.na(weights), self),
          isTRUE(all.equal(weights, actual$importance, tolerance = 1e-12)),
          all(abs(weights[!self] - x$weight[!self]) < 1e-9))
gmt <- readLines(file.path(args[1], "regulons.gmt"))
in_gmt <- sub("\\([0-9]+g\\).*", "", gmt)
stopifnot(all(actual$in_gmt == as.integer(x$TF %in% in_gmt)))
s <- fread(file.path(args[3], "by_tf.tsv"), na.strings = "NA")
stopifnot(setequal(s$TF, x$TF), !anyDuplicated(s$TF))
for (i in seq_len(nrow(s))) {
  v <- weights[x$TF == s$TF[i]]
  y <- v[!is.na(v)]
  ref <- if (length(y)) c(min(y), median(y), max(y)) else rep(NA_real_, 3)
  stopifnot(s$n_members[i] == length(v), s$n_edges[i] == length(y),
            s$in_gmt[i] == as.integer(s$TF[i] %in% in_gmt),
            isTRUE(all.equal(ref, c(s$min[i], s$median[i], s$max[i]), tolerance = 1e-10)))
}
cat("PASS  42  members", nrow(x), " matched", sum(!self), " self", sum(self), "\n")
