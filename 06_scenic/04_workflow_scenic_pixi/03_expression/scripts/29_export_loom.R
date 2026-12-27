# 第 29 步。输入为第 28 步目录和新运行名，输出为 loom/运行名/expression.loom。
# 只转换格式，不再取对数。写完后单独运行 check_loom.R 和 check_loom_reader.py。
args <- commandArgs(TRUE)
if (length(args) != 2L || !grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$", args[2]))
  stop("用法：29_export_loom.R 03_expression/normalized/rice rice")
out <- file.path("03_expression/loom", args[2])
if (file.exists(out) || !is.na(Sys.readlink(out))) stop(out, " 已存在，请复检或换运行名。")
suppressPackageStartupMessages(library(Matrix))

x <- readRDS(file.path(args[1], "log1p_cp10k.rds"))
info <- read.delim(file.path(args[1], "normalization.tsv"), colClasses = "character",
                   na.strings = NULL, quote = "", check.names = FALSE)
valid_ids <- function(ids) {
  !is.null(ids) && !anyNA(ids) && !anyDuplicated(ids) && all(nzchar(trimws(ids)))
}
if (!inherits(x, "dgCMatrix") || any(dim(x) == 0L) ||
    !valid_ids(rownames(x)) || !valid_ids(colnames(x))) stop("矩阵格式或行列名异常。")
validObject(x)
if (any(!is.finite(x@x)) || any(x@x <= 0)) stop("需要第 28 步的稀疏非负表达矩阵。")
if (!identical(colnames(x), info$metacell_id) ||
    !identical(diff(x@p), as.integer(info$n_genes_kept))) stop("列编号、顺序或检出基因数不符。")

# SCopeLoomR 的输入为基因 × metacell。完成并关闭 HDF5 后才发布结果。
export <- function() {
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(".loom-", tmpdir = dirname(out))
  if (!dir.create(tmp)) stop("无法创建临时目录。")
  on.exit(if (dir.exists(tmp)) unlink(tmp, recursive = TRUE))
  path <- file.path(tmp, "expression.loom")
  loom <- SCopeLoomR::build_loom(file.name = path, dgem = as.matrix(x), default.embedding = NULL)
  loom$close()
  if (!file.exists(path) || file.size(path) <= 0) stop("Loom 写入失败。")
  if (system2("mv", c("-nT", "--", shQuote(tmp), shQuote(out))) != 0L || dir.exists(tmp))
    stop("输出目录已存在或移动失败。")
}
export()
cat("已导出", file.path(out, "expression.loom"), nrow(x), "个基因 ×", ncol(x), "个 metacell。\n")
