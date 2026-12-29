# 59C。复现第 35 步，在同一份 AUC 上改变器官内权重，拆分两份重复的均值差。
source("08_sample_audit/step58/scripts/read_rice.R")
run <- commandArgs(TRUE)
if (length(run) != 1 || !grepl("^[A-Za-z0-9_-]+$", run)) stop("用法 59c_activity.R 运行名")
out <- file.path("08_sample_audit/step59/activity", run)
require_new(out)
d <- read_rice()
a <- d$auc
m <- d$meta
ids <- colnames(a)
ref <- read_matrix("06_downstream/organ_activity/rice/organ_mean.tsv")
z <- read_matrix("06_downstream/organ_activity/rice/top_z.tsv")
stopifnot(identical(rownames(ref), ids), identical(colnames(ref), levels(m$organ)))
variable <- apply(a, 2, function(x) diff(range(x)) > 0)
by_organ <- function(o) {
  i <- m$organ == o
  types <- sort(unique(m$cell_type[i]))
  # 每份重复内，矩阵的每一行是一个原始细胞类型的均值。
  block <- function(rep_id) {
    j <- i & m$replicate == rep_id
    k <- match(m$cell_type[j], types)
    n <- tabulate(k, length(types))
    stopifnot(all(n > 0))
    list(w = n/sum(n), mu = rowsum(a[j, ], k)/n, pooled = colMeans(a[j, ]))
  }
  x <- block("Rep1")
  y <- block("Rep2")
  raw <- colMeans(a[i, ])
  stopifnot(max(abs(raw - ref[, o])) < 1e-12)
  # 样本等权保留各自组成。类型等权先在每份样本内对类型均值取平均。
  samples <- (x$pooled + y$pooled)/2
  t1 <- colMeans(x$mu)
  t2 <- colMeans(y$mu)
  types_mean <- (t1 + t2)/2
  mix <- colSums((y$w - x$w) * (x$mu + y$mu)/2)
  within <- colSums((x$w + y$w) * (y$mu - x$mu)/2)
  gap <- y$pooled - x$pooled
  stopifnot(max(abs(gap - mix - within)) < 1e-12)
  data.frame(organ = o, regulon = ids, variable = variable, metacell = raw,
             sample_equal = samples, type_equal = types_mean, rep1 = x$pooled, rep2 = y$pooled,
             rep2_minus_rep1 = gap, composition_part = mix, within_type_part = within,
             type_equal_rep1 = t1, type_equal_rep2 = t2)
}
detail <- do.call(rbind, lapply(levels(m$organ), by_organ))
summary <- do.call(rbind, lapply(split(detail[detail$variable, ], detail$organ[detail$variable]), function(g) {
  data.frame(organ = g$organ[1], n_regulons = nrow(g),
             sample_minus_original_mae = mean(abs(g$sample_equal - g$metacell)),
             type_minus_original_mae = mean(abs(g$type_equal - g$metacell)),
             rep_gap_mae = mean(abs(g$rep2_minus_rep1)),
             type_equal_gap_mae = mean(abs(g$type_equal_rep2 - g$type_equal_rep1)),
             composition_mae = mean(abs(g$composition_part)), within_type_mae = mean(abs(g$within_type_part)))
}))

# 第 35 步挑选的是跨器官标准差前 30 和前 6，并非器官内 AUC 排名。
select <- function(method) {
  mat <- matrix(detail[[method]], nrow = length(ids), dimnames = list(ids, levels(m$organ)))
  s <- apply(mat, 1, sd)
  order_ids <- order(-s, ids)
  ranking <- match(seq_along(ids), order_ids[s[order_ids] > 0])
  if (method == "metacell") {
    top <- mat[order_ids[1:30], ]
    stopifnot(identical(dimnames(z), dimnames(top)), max(abs(t(scale(t(top))) - z)) < 1e-9)
  }
  data.frame(method, regulon = ids, sd_organ = s, rank = ranking)
}
selection <- do.call(rbind, lapply(c("metacell","sample_equal","type_equal"), select))
save_result(out, function(folder) {
  write_tsv(detail, file.path(folder, "activity.tsv"))
  write_tsv(summary, file.path(folder, "by_organ.tsv"))
  write_tsv(selection, file.path(folder, "selection.tsv"))
})
cat("PASS 59C means", nrow(detail), "weighting rows", nrow(selection), "step 35 reproduced\n")
