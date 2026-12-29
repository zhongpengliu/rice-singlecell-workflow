# 58A。输入固定为第 26、33、57 步的 rice。按器官和原始细胞类型匹配两份样本。
source("08_sample_audit/step58/scripts/read_rice.R")
run <- commandArgs(TRUE)
if (length(run) != 1 || !grepl("^[A-Za-z0-9_-]+$", run)) stop("用法 58a_pairs.R 运行名")
out <- file.path("08_sample_audit/step58/pairs", run)
require_new(out)
d <- read_rice()
a <- d$auc
m <- d$meta
p <- d$pairs
p$is_unknown_cell_type <- as.logical(p$is_unknown_cell_type)
p$small <- pmin(p$n_metacells_Rep1, p$n_metacells_Rep2) < 3
active <- apply(a, 2, function(z) diff(range(z)) > 0)
p$sample1 <- paste0(p$organ, "_Rep1")
p$sample2 <- paste0(p$organ, "_Rep2")

# 每个 metacell 等权。两列同一行对应同一器官的同类细胞，不跨器官配对植株。
means <- function(rep_id) {
  take <- m$replicate == rep_id
  rowsum(a[take, ], d$index[take]) / tabulate(d$index[take], nrow(p))
}
x <- means("Rep1")
y <- means("Rep2")
paired <- data.frame(organ = rep(p$organ, ncol(a)), cell_type = rep(p$cell_type, ncol(a)),
                     regulon = rep(colnames(a), each = nrow(p)), auc1 = c(x), auc2 = c(y),
                     delta_2_minus_1 = c(y - x))

# 只在计算相关时保留 10 位小数，让浮点舍入造成的微小差异按并列处理。
corr <- function(u, v, method = "spearman") {
  u <- round(u, 10)
  v <- round(v, 10)
  if (diff(range(u)) == 0 || diff(range(v)) == 0) return(NA_real_)
  cor(u, v, method = method)
}
profile <- function(u, v) {
  u <- u[active]
  v <- v[active]
  nz <- u > 0 | v > 0
  data.frame(n_regulons = length(u), nonzero_either = sum(nz),
             pearson = corr(u, v, "pearson"), spearman = corr(u, v),
             spearman_nonzero = if (sum(nz) > 1) corr(u[nz], v[nz]) else NA_real_,
             mae = mean(abs(u - v)), rmse = sqrt(mean((u - v)^2)))
}
pair_stats <- do.call(rbind, lapply(seq_len(nrow(p)), function(i) profile(x[i, ], y[i, ])))

# 同时比较样本的原有细胞组成、各细胞类型等权两种均值。
organs <- do.call(rbind, lapply(unique(p$organ), function(o) {
  i <- p$organ == o
  j <- m$organ == o
  u <- colMeans(a[j & m$replicate == "Rep1", ])
  v <- colMeans(a[j & m$replicate == "Rep2", ])
  data.frame(organ = o, weighting = c("metacell","cell_type"), types = sum(i),
             rbind(profile(u, v), profile(colMeans(x[i, ]), colMeans(y[i, ]))))
}))

# 换方向逐个看 Regulon。器官内中心化可减弱不同器官平均活性差异带来的相关。
keep <- !p$small & !p$is_unknown_cell_type
center <- function(z) z - ave(z, p$organ)
regulons <- do.call(rbind, lapply(seq_len(ncol(a)), function(j) {
  u <- x[, j]
  v <- y[, j]
  data.frame(regulon = colnames(a)[j], variable = active[j], positive_mc = sum(a[, j] > 0),
             positive_pairs = sum(u > 0 & v > 0), pearson = corr(u, v, "pearson"),
             spearman = corr(u, v), centered_spearman = corr(center(u), center(v)),
             known_ge3_spearman = corr(u[keep], v[keep]), mae = mean(abs(u - v)))
}))
save_result(out, function(folder) {
  write_tsv(cbind(p, pair_stats), file.path(folder, "pairs.tsv"))
  write_tsv(organs, file.path(folder, "organs.tsv"))
  write_tsv(regulons, file.path(folder, "regulons.tsv"))
  write_tsv(paired, file.path(folder, "paired_auc.tsv"))
})
cat("PASS 58A  pairs", nrow(p), "known_ge3", sum(keep), "variable", sum(active),
    "median Spearman", median(pair_stats$spearman), "\n")
