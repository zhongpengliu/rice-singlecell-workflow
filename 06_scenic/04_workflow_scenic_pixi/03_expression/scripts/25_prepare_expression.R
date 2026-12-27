# 第 25 步。在项目根目录运行，参数为按器官命名的 Seurat 列表 RDS 和运行名。
# 只提取 RNA counts，不过滤、不归一化、不合并细胞。结果在 03_expression/single_cell/运行名/。
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || !grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$", args[2]))
  stop("用法：Rscript --vanilla 03_expression/scripts/25_prepare_expression.R 输入.rds 运行名")
out <- file.path("03_expression/single_cell", args[2])
if (file.exists(out) || !is.na(Sys.readlink(out)))
  stop(out, " 已存在，请运行 check_expression.R 或换运行名。")

suppressPackageStartupMessages({
  library(Matrix)
  library(SeuratObject)
  library(data.table)
})
setDTthreads(1)
msu <- fread("02_database/gene_annotation/genes.tsv", sep = "\t", quote = "", select = "gene_id")$gene_id
plant <- readLines("02_database/tf_mapping/planttfdb_tfs.txt")
main <- readLines("02_database/database_validation/annotated_tfs.txt")
lab <- readLines("02_database/database_validation/experimental_tfs.txt")
# 固定本版参考表的范围，表达输入可以是其中的子集。
refs <- list(msu, plant, main, lab)
if (!identical(lengths(refs), c(55986L, 1862L, 771L, 28L)) ||
    any(vapply(refs, anyDuplicated, integer(1)) > 0L) ||
    !all(c(plant, main) %in% msu) || !all(lab %in% main))
  stop("请复检第 16、17、24 步的基因表和 TF 名单。")

# 仅对 MSU7 表能证实的 LOC-Os 编号恢复下划线。保留原名、未匹配行和全部零表达基因。
gene_table <- function(source) {
  candidate <- sub("^LOC-Os([0-9]{2}g[0-9]{5})$", "LOC_Os\\1", source)
  fix <- source != candidate & candidate %in% msu & !source %in% msu
  id <- source
  id[fix] <- candidate[fix]
  if (anyDuplicated(id)) stop("同一 MSU7 编号对应多行，请核对输入，不自动相加。")
  if (!any(id %in% msu)) stop("没有基因匹配 MSU7，请检查输入编号体系。")
  data.table(gene_id = id, source_id = source,
             id_status = ifelse(fix, "restored", ifelse(id %in% msu, "exact", "unmatched")),
             planttfdb = as.integer(id %in% plant), annotated_tf = as.integer(id %in% main),
             experimental_tf = as.integer(id %in% lab))
}

# 检查文本可直接写入 TSV。器官、细胞名和基因名必须唯一。
check_text <- function(x, field, unique_id = FALSE) {
  if (!length(x) || anyNA(x) || any(!nzchar(trimws(x))) || any(grepl("[\t\r\n]", x)))
    stop(field, " 含缺失值、空白或制表符、换行符。")
  if (unique_id && anyDuplicated(x)) stop(field, " 重复：", x[anyDuplicated(x)])
}

objects <- readRDS(args[1])
if (!is.list(objects) || !length(objects)) stop("输入须为按器官命名的非空 Seurat 列表。")
check_text(names(objects), "器官名", TRUE)
blocks <- metadata <- pca <- list()
fields <- c("replicate", "barcode", "author_cell_id", "author_sample")

for (organ in names(objects)) {
  obj <- objects[[organ]]
  if (!inherits(obj, "Seurat") || !"RNA" %in% Assays(obj)) stop(organ, " 缺少 Seurat RNA assay。")
  layers <- Layers(obj[["RNA"]], search = NA)
  if (!identical(grep("^counts($|\\.)", layers, value = TRUE), "counts"))
    stop(organ, " 需要单一 RNA counts 层。请检查分层并在输入副本中合并 counts。")
  x <- LayerData(obj, assay = "RNA", layer = "counts")
  if (!inherits(x, "dgCMatrix")) stop(organ, " 需要内存中的 dgCMatrix 稀疏计数。")
  validObject(x)
  check_text(rownames(x), paste(organ, "基因名"), TRUE)
  check_text(colnames(x), paste(organ, "细胞名"), TRUE)
  if (any(!is.finite(x@x)) || any(x@x < 0) || any(x@x != floor(x@x)))
    stop(organ, " RNA counts 必须是有限的非负整数。")
  x <- drop0(x)
  if (any(diff(x@p) == 0L)) stop(organ, " 有总计数为零的细胞，请检查上游对象。")
  if (!length(blocks)) genes <- gene_table(rownames(x))
  if (!identical(rownames(x), genes$source_id))
    stop(organ, " 的 RNA 基因集合或行顺序不同，请先核对各器官的参考版本和顺序。")

  md <- obj[[]]
  if (!identical(rownames(md), colnames(x)) || !identical(colnames(obj), colnames(x)))
    stop(organ, " 细胞名或元数据顺序不一致。")
  if (!all(c("sample", "cell_type") %in% names(md))) stop(organ, " 缺少 sample 或 cell_type 列。")
  if ("analysis_group" %in% names(md) && !all(as.character(md$analysis_group) == organ))
    stop(organ, " 与元数据 analysis_group 不符。")
  check_text(as.character(md$sample), paste(organ, "sample"))
  check_text(as.character(md$cell_type), paste(organ, "cell_type"))
  cells <- data.table(cell_id = colnames(x), organ = organ, sample = as.character(md$sample),
                      cell_type = as.character(md$cell_type))
  for (field in fields) {
    value <- if (field %in% names(md)) as.character(md[[field]]) else rep(".", ncol(x))
    check_text(value, field)
    set(cells, j = field, value = value)
  }
  cells[, total_umi := as.numeric(Matrix::colSums(x))]
  cells[, n_genes := diff(x@p)]
  if (("nCount_RNA" %in% names(md) && !all(md$nCount_RNA == cells$total_umi)) ||
      ("nFeature_RNA" %in% names(md) && !all(md$nFeature_RNA == cells$n_genes)))
    stop(organ, " RNA 计数与原对象的 nCount_RNA 或 nFeature_RNA 不一致。")
  blocks[[organ]] <- x
  metadata[[organ]] <- cells

  # 有 PCA 时只保留原有坐标，按器官分别存放，不拼成共同的降维空间。
  if ("pca" %in% Reductions(obj)) {
    pc <- Embeddings(obj, "pca")
    if (!identical(rownames(pc), colnames(x)) || any(!is.finite(pc))) stop(organ, " PCA 行名或数值异常。")
    pca[[organ]] <- pc
  }
  cat(organ, ncol(x), "个细胞，", sum(cells$total_umi), "UMI\n")
}

cells <- rbindlist(metadata)
check_text(cells$cell_id, "跨器官的 cell_id", TRUE)
if (sum(vapply(blocks, function(x) length(x@x), numeric(1))) > .Machine$integer.max)
  stop("非零总数超过 dgCMatrix 的索引上限，须分批处理。")
counts <- do.call(cbind, unname(blocks))
rownames(counts) <- genes$gene_id
if (!identical(colnames(counts), cells$cell_id)) stop("合并后的列顺序异常。")
genes[, n_cells := tabulate(counts@i + 1L, nbins = nrow(counts))]
genes[, total_umi := as.numeric(Matrix::rowSums(counts))]
summary_table <- cells[, .(n_cells = .N, n_cell_types = uniqueN(cell_type),
                           total_umi = sum(total_umi), nonzero = sum(as.numeric(n_genes))),
                       by = .(organ, sample)]

# 先写到专用临时目录，全部成功后才发布。出错只清理自己的临时文件，绝不覆盖已有结果。
save_result <- function() {
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(".prepare-", tmpdir = dirname(out))
  if (!dir.create(tmp)) stop("无法创建临时目录。")
  on.exit(if (dir.exists(tmp)) unlink(tmp, recursive = TRUE))
  saveRDS(counts, file.path(tmp, "counts.rds"))
  fwrite(cells, file.path(tmp, "cells.tsv"), sep = "\t", quote = FALSE)
  fwrite(genes, file.path(tmp, "genes.tsv"), sep = "\t", quote = FALSE)
  fwrite(summary_table, file.path(tmp, "sample_summary.tsv"), sep = "\t", quote = FALSE)
  if (length(pca)) saveRDS(pca, file.path(tmp, "pca_by_organ.rds"))
  if (system2("mv", c("-nT", shQuote(tmp), shQuote(out))) != 0L || dir.exists(tmp))
    stop("输出已存在或移动失败，未覆盖旧结果。")
}
save_result()
cat("已保存", nrow(counts), "个基因 ×", ncol(counts), "个细胞。请查看", out,
    "中的 sample_summary.tsv，再单独运行 check_expression.R。\n")
