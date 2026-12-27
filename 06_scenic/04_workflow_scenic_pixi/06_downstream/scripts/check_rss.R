# 第 39 步。用显式的熵公式复算所有分组，不调用 philentropy。
source("06_downstream/scripts/io.R")
args <- commandArgs(TRUE)
if (length(args) != 3L) stop("用法：check_rss.R auc.csv metacells.tsv 输出目录")
dat <- read_activity(args[1], args[2])
a <- dat$auc
out <- args[3]
rows <- read.delim(file.path(out, "rss_ranks.tsv"), quote = "", check.names = FALSE, colClasses = c(group = "character"))
groups <- list(organ = dat$meta$organ, cell_type = dat$meta$cell_group)
stopifnot(nrow(rows) == ncol(a) * sum(vapply(groups, nlevels, integer(1))))
entropy <- function(x) {
  p <- x[x > 0]
  -sum(p * log2(p))
}
for (name in names(groups)) {
  g <- groups[[name]]
  stem <- file.path(out, paste0("rank_", name))
  stopifnot(identical(list.files(stem), sort(sprintf("%02d.png", seq_len(nlevels(g))))),
            all(file.size(list.files(stem, full.names = TRUE)) > 1000),
            identical(readBin(paste0(stem, ".pdf"), "raw", 4), charToRaw("%PDF")))
  tab <- read_matrix(file.path(out, paste0("rss_", name, ".tsv")))
  stopifnot(identical(rownames(tab), colnames(a)), identical(colnames(tab), levels(g)))
  # 通过分数表独立重建热图行序。所有组分数均有定义的行才会显示。
  shown <- tab[complete.cases(tab), , drop = FALSE]
  ix <- if (nrow(shown) > 1) hclust(dist(shown), method = "complete")$order else 1L
  order_file <- file.path(out, paste0("heatmap_", name, "_order.txt"))
  stopifnot(identical(readLines(order_file), rownames(shown)[ix]))
  for (k in levels(g)) {
    q <- as.numeric(g == k) / sum(g == k)
    want <- apply(a, 2, function(x) {
      if (sum(x) == 0) return(NA_real_)
      p <- x / sum(x)
      1 - entropy((p + q) / 2) + (entropy(p) + entropy(q)) / 2
    })
    rank <- rows[rows$grouping == name & rows$group == k, ]
    seen <- setNames(as.numeric(tab[, k]), rownames(tab))
    ix <- match(rank$regulon, names(want))
    stopifnot(nrow(rank) == ncol(a), !anyNA(ix), !anyDuplicated(ix), all(rank$n_metacells == sum(g == k)),
              identical(is.na(want), is.na(seen)), max(abs(seen - want), na.rm = TRUE) < 1e-9,
              isTRUE(all.equal(rank$RSS, unname(want[ix]), tolerance = 1e-9)),
              all(diff(na.omit(rank$RSS)) <= 1e-12),
              identical(rank$rank, ifelse(is.na(rank$RSS), NA_integer_, seq_len(nrow(rank)))))
  }
}
check_plots(out, c("top_organ", "top_cell_type", "heatmap_organ", "heatmap_cell_type"))
cat("PASS  39  scores", nrow(rows), " zero_sum_regulons", sum(colSums(a) == 0), "\n")
