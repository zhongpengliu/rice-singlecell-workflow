# 第 37 步。PCA 用矩阵乘积和特征值核对，避免主成分符号不唯一的问题。
source("06_downstream/scripts/io.R")
args <- commandArgs(TRUE)
if (length(args) != 3L) stop("用法：check_embedding.R auc.csv metacells.tsv 输出目录")
x <- read_activity(args[1], args[2])$auc
d <- args[3]
u <- read_matrix(file.path(d, "umap.tsv"))
pc <- read_matrix(file.path(d, "pca.tsv"))
v <- read_matrix(file.path(d, "loadings.tsv"))
frac <- read.delim(file.path(d, "variance.tsv"))
keep <- apply(x, 2, function(col) diff(range(col)) > 0)
k <- min(50L, nrow(x) - 1L, sum(keep) - 1L)
stopifnot(identical(rownames(u), rownames(x)), identical(rownames(pc), rownames(x)),
          identical(rownames(v), colnames(x)), identical(colnames(u), c("UMAP1", "UMAP2")),
          identical(colnames(pc), paste0("PC", seq_len(k))), identical(colnames(v), colnames(pc)),
          identical(frac$PC, colnames(pc)), all(is.na(v[!keep, ])), all(is.finite(v[keep, ])),
          all(is.finite(u)), all(is.finite(pc)))
z <- apply(x[, keep, drop = FALSE], 2, function(a) pmin(10, pmax(-10, (a - mean(a)) / sd(a))))
q <- v[keep, , drop = FALSE]
ev <- eigen(crossprod(z), symmetric = TRUE, only.values = TRUE)$values
stopifnot(max(abs(z %*% q - pc)) < 1e-8, max(abs(crossprod(q) - diag(k))) < 1e-8,
          max(abs(frac$fraction - ev[seq_len(k)] / sum(ev))) < 1e-8,
          max(abs(frac$sd - sqrt(pmax(0, ev[seq_len(k)]) / (nrow(x) - 1)))) < 1e-7,
          max(abs(frac$cumulative - cumsum(frac$fraction))) < 1e-10,
          max(abs(colSums(pc^2) / sum(z^2) - frac$fraction)) < 1e-8)

# 在同一锁定环境、同一线程设置下重跑 UMAP，检查导出的坐标是否一致。
set.seed(42)
u2 <- uwot::umap(x, n_neighbors = 30, metric = "correlation", min_dist = 0.3, spread = 1,
                 n_threads = 1, n_sgd_threads = 1, scale = FALSE, verbose = FALSE)
if (max(abs(u2 - u)) > 1e-5) stop("同种子 UMAP 坐标不符，请复核线程和软件环境。")
check_plots(d, c("umap_organ", "umap_cell_type", "pca_organ", "pca_cell_type", "elbow", "loadings"))
cat("PASS  37  rows", nrow(x), " PCs", k, " excluded_constant", sum(!keep), "\n")
