# 只处理文件和编号。各步的计算和复检写在各自的脚本中。
require_new <- function(out) {
  if (file.exists(out) || !is.na(Sys.readlink(out))) stop(out, " 已存在，请复检或换新目录。")
}

# 所有文件写完后一起发布。并发运行时 GNU mv -nT 可防止覆盖同名目录。
save_result <- function(out, write_files) {
  require_new(out)
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(".write-", tmpdir = dirname(out))
  if (!dir.create(tmp)) stop("无法创建临时目录。")
  on.exit(if (dir.exists(tmp)) unlink(tmp, recursive = TRUE))
  write_files(tmp)
  if (system2("mv", c("-nT", "--", shQuote(tmp), shQuote(out))) != 0L || dir.exists(tmp))
    stop("移动失败或目标已存在，未覆盖。")
  cat("已保存", out, "。请单独运行对应复检脚本。\n")
}

read_labels <- function(path) {
  x <- read.delim(path, colClasses = "character", check.names = FALSE, quote = "", na.strings = NULL)
  if (!nrow(x) || anyDuplicated(names(x))) stop("空表或列名重复。")
  x
}

write_tsv <- function(x, path) {
  write.table(x, path, quote = FALSE, sep = "\t", row.names = FALSE, na = "NA")
}

write_matrix <- function(x, path) {
  write_tsv(data.frame(id = rownames(x), x, check.names = FALSE), path)
}

read_matrix <- function(path) {
  x <- read_labels(path)
  if (names(x)[1] != "id" || anyDuplicated(x$id) || ncol(x) < 2) stop(path, " 的行名或列名异常。")
  m <- as.matrix(x[, -1, drop = FALSE])
  rownames(m) <- x$id
  m[m == "NA"] <- NA
  missing <- is.na(m)
  storage.mode(m) <- "double"
  if (any(is.na(m) != missing)) stop(path, " 中有非数值。")
  m
}

read_meta <- function(path, cells) {
  meta <- read_labels(path)
  fields <- c("metacell_id", "organ", "cell_type", "replicate", "sample", "is_unknown_cell_type")
  if (!all(fields %in% names(meta)) || anyDuplicated(meta$metacell_id) || anyDuplicated(cells) ||
      !setequal(cells, meta$metacell_id) || any(!nzchar(trimws(unlist(meta[fields])))) ||
      !all(meta$is_unknown_cell_type %in% c("TRUE", "FALSE"))) stop("请核对第 26 步的列信息与 metacell ID。")
  meta <- meta[match(cells, meta$metacell_id), , drop = FALSE]
  unknown <- meta$is_unknown_cell_type == "TRUE"
  if ("Unknown" %in% meta$cell_type[!unknown]) stop("已知标签和 Unknown 重名。")
  types <- sort(unique(meta$cell_type[!unknown]))
  if (any(unknown)) types <- c(types, "Unknown")
  meta$cell_group <- factor(ifelse(unknown, "Unknown", meta$cell_type), levels = types)
  rice <- c("Culm", "Flag_Leaf", "Leaf", "Root", "SAM", "Tiller_Bud", "SP", "Spikelet")
  groups <- unique(meta$organ)
  meta$organ <- factor(meta$organ, levels = c(intersect(rice, groups), sort(setdiff(groups, rice))))
  meta
}

read_activity <- function(auc, metadata) {
  x <- read.csv(auc, check.names = FALSE, quote = "", colClasses = c(Cell = "character"),
                na.strings = NULL)
  if (ncol(x) < 2 || nrow(x) < 2 || names(x)[1] != "Cell" || anyDuplicated(names(x)) ||
      anyDuplicated(x$Cell) || !all(grepl("\\(\\+\\)$", names(x)[-1]))) stop("AUCell 表头或行名异常。")
  a <- as.matrix(x[, -1, drop = FALSE])
  rownames(a) <- x$Cell
  if (!is.numeric(a) || any(!is.finite(a)) || min(a) < 0 || max(a) > 1) stop("AUC 数值异常。")
  list(auc = a, meta = read_meta(metadata, x$Cell))
}

check_plots <- function(out, names) {
  for (name in names) {
    pdf <- file.path(out, paste0(name, ".pdf"))
    png <- file.path(out, paste0(name, ".png"))
    stopifnot(file.size(pdf) > 1000, file.size(png) > 1000,
              identical(readBin(pdf, "raw", 4), charToRaw("%PDF")),
              identical(readBin(png, "raw", 4), as.raw(c(137, 80, 78, 71))))
  }
}
