# 第 27 步。参数依次为第 26 步目录、第 25 步 genes.tsv、正式排名库、输出运行名。
# 只筛选基因。原始 UMI 不变，所有 metacell 保留。完成后先看 gene_filter.tsv。
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L || !grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$", args[4]))
  stop("用法：Rscript --vanilla 03_expression/scripts/27_filter_genes.R 输入目录 genes.tsv 排名库.feather 运行名")
out <- file.path("03_expression/gene_filter", args[4])
if (file.exists(out) || !is.na(Sys.readlink(out))) stop(out, " 已存在，请复检或换运行名。")

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
})
setDTthreads(1)
global_cutoff <- 0.01
group_cutoff <- 0.50
min_group_size <- 3L

# 以文本读入编号，保留前导零。TF 标签只用于查看覆盖情况，不参与筛选。
read_fields <- function(path, fields) {
  x <- fread(path, sep = "\t", quote = "", na.strings = NULL, strip.white = FALSE,
             colClasses = "character")
  if (!nrow(x) || anyDuplicated(names(x)) || !all(fields %in% names(x)))
    stop(path, " 为空、缺列或有重复列名。")
  x <- x[, ..fields]
  if (anyNA(x) || any(vapply(x, function(v) any(!nzchar(trimws(v))), logical(1))))
    stop(path, " 存在缺失或空值。")
  x
}
genes <- read_fields(args[2], c("gene_id", "source_id", "planttfdb", "annotated_tf",
                                 "experimental_tf", "total_umi"))
meta <- read_fields(file.path(args[1], "metacells.tsv"),
                    c("metacell_id", "organ", "cell_type", "sample", "replicate",
                      "is_unknown_cell_type", "n_cells", "below_min", "total_umi", "n_genes"))
if (anyDuplicated(genes$gene_id) || anyDuplicated(genes$source_id) || anyDuplicated(meta$metacell_id))
  stop("基因或 metacell 编号重复。")
if (!all(c(genes$planttfdb, genes$annotated_tf, genes$experimental_tf) %in% c("0", "1")) ||
    any(genes$experimental_tf == "1" & genes$annotated_tf != "1")) stop("第 25 步 TF 标记异常。")

# 读取 Feather 的实际列名，排除唯一的 motif 编号列。无需加载所有排名数值。
if (!grepl("\\.genes_vs_motifs\\.rankings\\.feather$", args[3]))
  stop("请选择 genes_vs_motifs.rankings.feather 排名库。")
stream <- arrow::ReadableFile$create(args[3])
columns <- arrow::RecordBatchFileReader$create(stream)$schema$names
stream$close()
if (length(columns) < 2L || anyDuplicated(columns) || any(!nzchar(trimws(columns))) ||
    !"motifs" %in% columns) stop("排名库基因列或 motifs 列异常。")
ranked <- columns[columns != "motifs"]
motifs <- arrow::read_feather(args[3], col_select = "motifs")$motifs
if (!length(motifs) || anyNA(motifs) || any(!nzchar(motifs)) || anyDuplicated(motifs))
  stop("排名库 motif 编号缺失或重复。")

mc <- readRDS(file.path(args[1], "counts.rds"))
if (!inherits(mc, "dgCMatrix") || !identical(rownames(mc), genes$gene_id) ||
    !identical(colnames(mc), meta$metacell_id)) stop("矩阵行列必须与基因表和 metacell 表同序。")
invisible(validObject(mc))
if (any(!is.finite(mc@x)) || any(mc@x <= 0) || any(mc@x != floor(mc@x)) || any(diff(mc@p) == 0L))
  stop("需要第 26 步原始 UMI 稀疏矩阵，不能含空列或异常计数。")
if (!all(Matrix::rowSums(mc) == as.numeric(genes$total_umi)) ||
    !all(Matrix::colSums(mc) == as.numeric(meta$total_umi)) ||
    !all(diff(mc@p) == as.numeric(meta$n_genes))) stop("输入计数与第 25、26 步汇总不符。")

# 1 个及以上 UMI 记一次检出。全局和组内都按 metacell 个数计算，不按成员数加权。
detected <- mc > 0
n_detected <- as.integer(Matrix::rowSums(detected))
global_rate <- n_detected / ncol(mc)
in_db <- genes$gene_id %in% ranked
pass_global <- global_rate >= global_cutoff

# 同器官、同细胞类型的不同样本一起统计。保留旧版 table() 的组序，并列取第一组。
group <- paste(meta$organ, meta$cell_type, sep = "__")
sizes <- table(group)
if (length(sizes) != nrow(unique(meta[, .(organ, cell_type)]))) stop("器官和细胞类型拼接后重名。")
groups <- meta[match(names(sizes), group), .(organ, cell_type)]
groups[, n_metacells := as.integer(sizes)]
groups[, eligible := n_metacells >= min_group_size]
groups[, c("n_passing", "n_extra") := 0L]
best <- rep(NA_character_, nrow(mc))
max_rate <- numeric(nrow(mc))
for (i in which(groups$eligible)) {
  label <- names(sizes)[i]
  rate <- Matrix::rowMeans(detected[, group == label, drop = FALSE])
  higher <- rate > max_rate
  max_rate[higher] <- rate[higher]
  best[higher] <- label
  hit <- in_db & rate >= group_cutoff
  groups[i, n_passing := sum(hit)]
  groups[i, n_extra := sum(hit & !pass_global)]
}

# 先按未舍入比例做决定。每个基因都保留证据，包括未入库和从未检出的行。
pass_group <- max_rate >= group_cutoff
keep <- in_db & (pass_global | pass_group)
if (!any(keep)) stop("没有基因通过筛选，请核对基因编号和排名库。")
reason <- fcase(!in_db, "outside_rankings", n_detected == 0L, "undetected",
                pass_global & pass_group, "both", pass_global, "global_only",
                pass_group, "group_only", default = "below_cutoffs")
result <- data.table(gene_id = genes$gene_id, source_id = genes$source_id, in_rankings = in_db,
                     n_metacells_detected = n_detected, frac_metacells = round(global_rate, 6),
                     max_frac_in_group = round(max_rate, 6), best_group = best,
                     pass_global, pass_group, keep, reason,
                     planttfdb = genes$planttfdb, annotated_tf = genes$annotated_tf,
                     experimental_tf = genes$experimental_tf)

# 只取通过的原始行，保留过滤前的每列总 UMI，以备后续归一化。
filtered <- mc[keep, , drop = FALSE]
setnames(meta, c("total_umi", "n_genes"), c("total_umi_all", "n_genes_all"))
meta[, total_umi_kept := as.numeric(Matrix::colSums(filtered))]
meta[, n_genes_kept := diff(filtered@p)]
meta[, frac_umi_kept := round(total_umi_kept / as.numeric(total_umi_all), 6)]
if (any(meta$total_umi_kept == 0)) warning("过滤后存在零计数列，已保留，请检查 metacells.tsv。")

# 四份文件全部写好后一起发布，并发运行时也不覆盖已有目录。
save_result <- function() {
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(".filter-", tmpdir = dirname(out))
  if (!dir.create(tmp)) stop("无法创建临时输出目录。")
  on.exit(if (dir.exists(tmp)) unlink(tmp, recursive = TRUE))
  saveRDS(filtered, file.path(tmp, "counts.rds"))
  fwrite(result, file.path(tmp, "gene_filter.tsv"), sep = "\t", quote = FALSE, na = "NA")
  fwrite(meta, file.path(tmp, "metacells.tsv"), sep = "\t", quote = FALSE)
  fwrite(groups, file.path(tmp, "group_summary.tsv"), sep = "\t", quote = FALSE)
  if (system2("mv", c("-nT", "--", shQuote(tmp), shQuote(out))) != 0L || dir.exists(tmp))
    stop("输出已存在或移动失败，未覆盖旧结果。")
}
save_result()
cat("保留", sum(keep), "/", nrow(mc), "个基因，", ncol(mc), "个 metacell。全局通过",
    sum(in_db & pass_global), "，组内另加", sum(keep & !pass_global), "。\n")
cat("请查看", out, "中的 gene_filter.tsv 和 metacells.tsv，再单独运行 check_gene_filter.R。\n")
