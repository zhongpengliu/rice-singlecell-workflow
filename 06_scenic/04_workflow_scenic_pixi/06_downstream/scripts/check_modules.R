# 第 41 步。按合并表直接还原分组，逐个集合验证模块均值及分组均值。
source("06_downstream/scripts/io.R")
args <- commandArgs(TRUE)
if (length(args) != 6L) stop("用法：check_modules.R auc.csv metacells.tsv 第40步目录 输出目录 模块数 umap.tsv")
d <- args[4]
k <- as.integer(args[5])
tree <- readRDS(file.path(args[3], "tree.rds"))
dat <- read_activity(args[1], args[2])
a <- dat$auc
tab <- read.delim(file.path(d, "modules.tsv"), check.names = FALSE, quote = "")
n <- length(tree$labels)
merge_labels <- function(steps) {
  ids <- -seq_len(n)
  for (i in seq_len(steps)) ids[ids %in% tree$merge[i, ]] <- i
  paste0("M", match(ids, unique(ids)))
}
keep <- apply(a, 2, function(x) diff(range(x)) > 0)
stopifnot(k >= 2L, k <= n, identical(colnames(a)[keep], tree$labels),
          identical(tab$regulon, colnames(a)), all(is.na(tab$module[!keep])), all(is.na(tab$at_h6[!keep])),
          identical(tab$module[keep], merge_labels(n - k)),
          identical(tab$at_h6[keep], merge_labels(sum(tree$height <= 6))))
ids <- paste0("M", seq_len(k))
weights <- outer(tab$module, ids, "==")
weights[is.na(weights)] <- FALSE
expected <- a %*% sweep(weights, 2, colSums(weights), "/")
colnames(expected) <- ids
actual <- read_matrix(file.path(d, "activity.tsv"))
stopifnot(identical(dimnames(expected), dimnames(actual)), max(abs(expected - actual)) < 1e-10)
groups <- list(organ = dat$meta$organ, cell_type = dat$meta$cell_group)
for (name in names(groups)) {
  g <- groups[[name]]
  matrix <- read_matrix(file.path(d, paste0(name, ".tsv")))
  ref <- rowsum(expected, g, reorder = TRUE) / as.numeric(table(g))
  stopifnot(identical(dimnames(ref), dimnames(matrix)), max(abs(matrix - ref)) < 1e-10)
}
embedding <- read_matrix(args[6])
stopifnot(identical(rownames(embedding), rownames(a)), identical(colnames(embedding), c("UMAP1", "UMAP2")),
          identical(embedding, read_matrix(file.path(d, "umap.tsv"))))
check_plots(d, c("organ", "cell_type", "cuts", "module_csi", "tree_cut", paste0("umap_", ids)))
cat("PASS  41  modules", k, " sizes", colSums(weights), " same_as_h6", identical(tab$module, tab$at_h6), "\n")
