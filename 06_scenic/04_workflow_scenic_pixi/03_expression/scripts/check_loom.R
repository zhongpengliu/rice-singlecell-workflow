# 第 29 步，只读复检。用 hdf5r 分块读回，逐项对照原始 RDS，包含所有零。
args <- commandArgs(TRUE)
if (length(args) != 2L || !grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$", args[2]))
  stop("用法：check_loom.R 03_expression/normalized/rice rice")
suppressPackageStartupMessages(library(Matrix))
x <- readRDS(file.path(args[1], "log1p_cp10k.rds"))
tab <- read.delim(file.path(args[1], "normalization.tsv"), colClasses = "character",
                  na.strings = NULL, quote = "", check.names = FALSE)
stopifnot(inherits(x, "dgCMatrix"), validObject(x), all(dim(x) > 0L),
          identical(colnames(x), tab$metacell_id), !anyDuplicated(tab$metacell_id),
          identical(diff(x@p), as.integer(tab$n_genes_kept)))

check <- function() {
  h <- hdf5r::H5File$new(file.path("03_expression/loom", args[2], "expression.loom"), mode = "r")
  on.exit(h$close_all())
  genes <- as.character(h[["row_attrs/Gene"]][])
  cells <- as.character(h[["col_attrs/CellID"]][])
  m <- h[["matrix"]]
  # hdf5r 显示的两个维度与磁盘相反。固定按此规则转置，即使矩阵恰为方阵。
  stopifnot(identical(genes, rownames(x)), identical(cells, colnames(x)),
            !anyDuplicated(genes), !anyNA(genes), !anyNA(cells),
            all(nzchar(trimws(genes))), all(nzchar(trimws(cells))),
            all(m$dims == rev(dim(x))))
  for (first in seq(1L, ncol(x), 64L)) {
    j <- first:min(first + 63L, ncol(x))
    block <- t(m[j, , drop = FALSE])
    if (!all(dim(block) == c(nrow(x), length(j))) || any(!is.finite(block)) ||
        any(block < 0) || !all(block == as.matrix(x[, j, drop = FALSE])))
      stop("Loom 与第 28 步不一致，起始列为 ", first)
  }
}
check()
cat("PASS  29  genes", nrow(x), " metacells", ncol(x), " values", prod(dim(x)),
    " nonzero", length(x@x), "\n")
