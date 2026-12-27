# 第 26 步。项目根目录下运行，参数为第 25 步输入目录、输出运行名。
# 每个器官、细胞类型和独立样本各自聚类。保留全部细胞，原始 RNA UMI 求和。
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || !grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$", args[2]))
  stop("用法：Rscript --vanilla 03_expression/scripts/26_build_metacells.R 03_expression/single_cell/rice rice")
input <- args[1]
out <- file.path("03_expression/metacells", args[2])
if (file.exists(out) || !is.na(Sys.readlink(out))) stop(out, " 已存在，请复检或换一个运行名。")

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
})
setDTthreads(1)
dims <- 1:20
target <- 30L
minimum <- 10L

# 检查 PCA 与细胞表，先排除缺失、错序和重复，避免读大矩阵后才发现问题。
read_text <- function(name, fields) {
  x <- fread(file.path(input, name), sep = "\t", quote = "", select = fields,
             colClasses = "character", na.strings = NULL, strip.white = FALSE)
  if (!identical(names(x), fields) || !nrow(x) || anyNA(x) ||
      any(vapply(x, function(s) any(!nzchar(trimws(s)) | grepl("[\t\r\n]", s)), logical(1))))
    stop(name, " 缺列、缺值或包含异常字符。")
  x
}
cells <- read_text("cells.tsv", c("cell_id", "organ", "cell_type", "sample", "replicate", "total_umi", "n_genes"))
genes <- read_text("genes.tsv", c("gene_id", "total_umi", "n_cells"))
if (anyDuplicated(cells$cell_id) || anyDuplicated(genes$gene_id)) stop("细胞或基因编号不唯一。")
organs <- unique(cells$organ)
if (!file.exists(file.path(input, "pca_by_organ.rds")))
  stop("缺少 pca_by_organ.rds。需要原对象已有的器官内 PCA，本步不重算。")
pca <- readRDS(file.path(input, "pca_by_organ.rds"))
if (!is.list(pca) || anyDuplicated(names(pca)) || !setequal(names(pca), organs))
  stop("PCA 与细胞表的器官不一致。")
for (o in organs) {
  pc <- pca[[o]]
  if (!is.matrix(pc) || !is.numeric(pc) || ncol(pc) < max(dims) ||
      !identical(rownames(pc), cells$cell_id[cells$organ == o]) || any(!is.finite(pc[, dims])))
    stop(o, " PCA 需要前 20 个有效主成分，行名和顺序必须与 cells.tsv 对应。")
}

counts <- readRDS(file.path(input, "counts.rds"))
if (!inherits(counts, "dgCMatrix") || !identical(rownames(counts), genes$gene_id) ||
    !identical(colnames(counts), cells$cell_id)) stop("原始稀疏计数矩阵行列与输入表不一致。")
invisible(validObject(counts))
if (any(!is.finite(counts@x)) || any(counts@x <= 0) || any(counts@x != floor(counts@x)) ||
    any(diff(counts@p) == 0L)) stop("请检查第 25 步原始计数，不能含异常计数或空细胞。")
if (!all(Matrix::colSums(counts) == as.numeric(cells$total_umi)) ||
    !all(diff(counts@p) == as.numeric(cells$n_genes)) ||
    !all(Matrix::rowSums(counts) == as.numeric(genes$total_umi)) ||
    !all(tabulate(counts@i + 1L, nrow(counts)) == as.numeric(genes$n_cells)))
  stop("原始计数与第 25 步统计不一致。")


# 沿用旧版分组算法。目标 30 是均值参考，每组独立设种子。
partition_group <- function(emb, k) {
  if (k == 1L) return(rep(1L, nrow(emb)))
  set.seed(42)
  km <- stats::kmeans(emb, centers = k, nstart = 10, iter.max = 100,
                      algorithm = "Hartigan-Wong")
  cl <- km$cluster

  # 每轮先解散最小簇。该簇的细胞逐个找最近中心，可能分到不同的簇。
  repeat {
    sizes <- table(cl)
    if (length(sizes) == 1L || min(sizes) >= minimum) break
    small <- as.integer(names(sizes)[which.min(sizes)])
    keep <- setdiff(as.integer(names(sizes)), small)
    cent <- do.call(rbind, lapply(keep, function(j) colMeans(emb[cl == j, , drop = FALSE])))
    idx <- which(cl == small)
    x <- emb[idx, , drop = FALSE]
    d2 <- outer(rowSums(x^2), rowSums(cent^2), "+") - 2 * x %*% t(cent)
    cl[idx] <- keep[max.col(-d2, ties.method = "first")]
  }
  lev <- as.integer(names(sort(table(cl), decreasing = TRUE)))
  match(cl, lev)
}

# sample 为完整样本名。保留输入细胞顺序，按器官顺序和组名固定输出列顺序。
if (any(cells[, uniqueN(replicate), by = .(organ, sample)]$V1 != 1L))
  stop("同一器官和 sample 中出现多个 replicate，请先确认样本标签。")
groups <- cells[, .(rows = list(.I), replicate = replicate[1], n_cells = .N,
                    total_umi = sum(as.numeric(total_umi))), by = .(organ, cell_type, sample)]
groups <- groups[order(match(organ, organs), tolower(cell_type), cell_type, sample, method = "radix")]
groups[, k_initial := pmax(1L, as.integer(round(n_cells / target)))]
member <- integer(nrow(cells))
ids <- vector("list", nrow(groups))
offset <- 0L
for (g in seq_len(nrow(groups))) {
  idx <- groups$rows[[g]]
  o <- groups$organ[g]
  emb <- pca[[o]][cells$cell_id[idx], dims, drop = FALSE]
  cl <- partition_group(emb, groups$k_initial[g])
  member[idx] <- offset + cl
  ids[[g]] <- sprintf("%s__%s__%s__MC%03d", o, groups$cell_type[g], groups$sample[g], seq_len(max(cl)))
  offset <- offset + max(cl)
}
groups[, rows := NULL]
groups[, n_metacells := lengths(ids)]
groups[, small_merged := k_initial - n_metacells]
ids <- unlist(ids, use.names = FALSE)
if (any(member == 0L) || anyDuplicated(ids)) stop("存在未分配细胞或重复的 metacell 编号。")

# 每个细胞只对应一列。稀疏矩阵乘法对原始计数求和，不过滤或归一化。
assignment <- sparseMatrix(i = seq_along(member), j = member, x = 1,
                           dimnames = list(cells$cell_id, ids))
mc <- counts %*% assignment
if (!all(Matrix::rowSums(mc) == Matrix::rowSums(counts))) stop("聚合前后有基因的 UMI 总数不一致。")
links <- cells[, .(cell_id, organ, cell_type, sample, replicate, metacell_id = ids[member])]
meta <- links[match(ids, links$metacell_id), .(metacell_id, organ, cell_type, sample, replicate)]
meta[, is_unknown_cell_type := grepl("unknown", cell_type, ignore.case = TRUE)]
meta[, n_cells := tabulate(member, length(ids))]
meta[, below_min := n_cells < minimum]
meta[, total_umi := as.numeric(Matrix::colSums(mc))]
meta[, n_genes := diff(mc@p)]

# 先写临时目录，再整体移入新位置。并发运行也不能覆盖已完成的目录。
save_result <- function() {
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(".metacells-", tmpdir = dirname(out))
  if (!dir.create(tmp)) stop("无法创建临时目录。")
  on.exit(if (dir.exists(tmp)) unlink(tmp, recursive = TRUE))
  saveRDS(mc, file.path(tmp, "counts.rds"))
  fwrite(links, file.path(tmp, "cell_to_metacell.tsv"), sep = "\t", quote = FALSE)
  fwrite(meta, file.path(tmp, "metacells.tsv"), sep = "\t", quote = FALSE)
  fwrite(groups, file.path(tmp, "group_summary.tsv"), sep = "\t", quote = FALSE)
  if (system2("mv", c("-nT", "--", shQuote(tmp), shQuote(out))) != 0L || dir.exists(tmp))
    stop("输出已存在或移动失败，未覆盖旧结果。")
}
save_result()
cat(nrow(cells), "个细胞，", nrow(groups), "组，", nrow(mc), "个基因 ×", ncol(mc),
    "个 metacell。请查看", out, "中的 group_summary.tsv，再单独运行 check_metacells.R。\n")
