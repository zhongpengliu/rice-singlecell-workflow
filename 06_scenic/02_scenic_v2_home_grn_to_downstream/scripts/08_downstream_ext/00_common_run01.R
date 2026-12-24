# 08 共用预检与读写。由各子步骤 Rscript 在读取 config 后 source。
# 不在登录节点跑分析；不读取单细胞矩阵；不按 n_cells 加权。

require_packages <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, function(pkg) {
    requireNamespace(pkg, quietly = TRUE)
  }, logical(1))]
  if (length(missing)) {
    stop(
      "缺少 R 包，本脚本不会安装或改环境。请确认后手动安装：",
      paste(missing, collapse = ", ")
    )
  }
}

null_or_empty <- function(x) {
  is.null(x) || (length(x) == 1 && (is.na(x) || !nzchar(as.character(x))))
}

parse_unknown_flag <- function(x) {
  if (is.logical(x)) {
    if (any(is.na(x))) stop("is_unknown_cell_type 含 NA，拒绝静默丢弃。")
    return(x)
  }
  if (is.numeric(x)) {
    if (any(is.na(x))) stop("is_unknown_cell_type 含 NA，拒绝静默丢弃。")
    if (!all(x %in% c(0, 1))) {
      stop("is_unknown_cell_type 数值必须是 0/1。实际取值：",
           paste(sort(unique(x)), collapse = ", "))
    }
    return(as.logical(x))
  }
  raw <- trimws(as.character(x))
  if (any(is.na(x) | raw == "")) stop("is_unknown_cell_type 含空值或 NA，拒绝静默丢弃。")
  up <- toupper(raw)
  ok <- up %in% c("TRUE", "T", "1", "YES", "Y", "FALSE", "F", "0", "NO", "N")
  if (!all(ok)) {
    stop("无法解析 is_unknown_cell_type 的取值：",
         paste(unique(raw[!ok]), collapse = ", "))
  }
  up %in% c("TRUE", "T", "1", "YES", "Y")
}

stop_if_output_exists <- function(out_dir) {
  if (file.exists(out_dir)) {
    stop("输出目录已存在，拒绝覆盖：", out_dir)
  }
}

make_tmp_dir <- function(out_dir) {
  tmp <- paste0(out_dir, ".tmp")
  if (file.exists(tmp)) {
    # 只清理本输出路径对应的失败残留 *.tmp，不删除已完成的正式目录（例如 02_variance_decomposition）。
    message("removing leftover tmp dir from a previous failed run (not a finished output): ", tmp)
    unlink(tmp, recursive = TRUE)
  }
  dir.create(dirname(out_dir), recursive = TRUE, showWarnings = FALSE)
  dir.create(tmp, recursive = TRUE)
  tmp
}

finalize_output_dir <- function(tmp, out_dir) {
  if (file.exists(out_dir)) stop("输出目录在写入过程中已出现，拒绝覆盖：", out_dir)
  ok <- file.rename(tmp, out_dir)
  if (!isTRUE(ok)) stop("无法将临时目录改名为正式输出：", tmp, " -> ", out_dir)
}

# 将 57 个 unknown metacell 单列为 "Unknown"（可在 config 改标签），
# 不并入其它细胞类型，也不丢弃。器官分析仍包含全部 3520 个。
add_cell_type_group <- function(meta, unknown_label) {
  if (!all(c("cell_type", "is_unknown_cell_type") %in% names(meta))) {
    stop("metadata 缺少 cell_type 或 is_unknown_cell_type 列：",
         paste(names(meta), collapse = ", "))
  }
  is_unk <- parse_unknown_flag(meta$is_unknown_cell_type)
  ct <- trimws(as.character(meta$cell_type))
  if (any(!is_unk & (is.na(meta$cell_type) | ct == ""))) {
    stop("存在非 unknown 的 metacell 缺少 cell_type，拒绝静默丢弃。行数：",
         sum(!is_unk & (is.na(meta$cell_type) | ct == "")))
  }
  known_types <- sort(unique(ct[!is_unk]))
  if (unknown_label %in% known_types) {
    stop("unknown 分组标签 '", unknown_label,
         "' 已出现在非 unknown 的 cell_type 中，请改 config 中的 unknown_label。")
  }
  group <- ifelse(is_unk, unknown_label, ct)
  levels_ct <- c(known_types, unknown_label)
  meta$is_unknown <- is_unk
  meta$cell_type_group <- factor(group, levels = levels_ct)
  meta
}

read_auc_and_meta <- function(cfg) {
  expected_n_metacells <- as.integer(cfg$parameters$expected_n_metacells)
  expected_n_regulons <- as.integer(cfg$parameters$expected_n_regulons)
  expected_n_unknown <- as.integer(cfg$parameters$expected_n_unknown)
  unknown_label <- cfg$parameters$unknown_label
  if (null_or_empty(unknown_label)) unknown_label <- "Unknown"

  auc_header <- readLines(cfg$inputs$auc, n = 1L, encoding = "UTF-8")
  auc_cols <- strsplit(auc_header, ",", fixed = TRUE)[[1]]
  if (!length(auc_cols) || auc_cols[[1]] != "Cell") {
    stop("AUCell 表头第一列不是 Cell：", paste(head(auc_cols, 3), collapse = ","))
  }
  auc <- read.csv(cfg$inputs$auc, row.names = 1, check.names = FALSE)
  if (nrow(auc) != expected_n_metacells || ncol(auc) != expected_n_regulons) {
    stop("AUCell 形状为 ", nrow(auc), " x ", ncol(auc),
         "，期望 ", expected_n_metacells, " x ", expected_n_regulons)
  }
  if (!all(grepl("^LOC-Os.*\\(\\+\\)$", colnames(auc)))) {
    stop("AUCell 列名必须全部为 LOC-Os*(+)，异常例：",
         paste(head(colnames(auc)[!grepl("^LOC-Os.*\\(\\+\\)$", colnames(auc))], 5), collapse = ", "))
  }
  stopifnot(!anyDuplicated(colnames(auc)), all(vapply(auc, is.numeric, logical(1))))
  auc <- as.matrix(auc)
  stopifnot(all(is.finite(auc)), all(auc >= 0))

  required_meta <- c("metacell_id", "organ", "cell_type", "replicate", "is_unknown_cell_type")
  meta <- read.delim(cfg$inputs$metadata, check.names = FALSE, stringsAsFactors = FALSE)
  if (!all(required_meta %in% names(meta))) {
    stop("metadata 缺少必要列：",
         paste(setdiff(required_meta, names(meta)), collapse = ", "))
  }
  if (anyDuplicated(meta$metacell_id)) stop("metadata 的 metacell_id 有重复")
  if (nrow(meta) != expected_n_metacells) {
    stop("metadata 行数为 ", nrow(meta), "，期望 ", expected_n_metacells)
  }
  rownames(meta) <- meta$metacell_id
  if (!setequal(rownames(auc), rownames(meta))) {
    stop("AUCell 的 Cell 与 metadata 的 metacell_id 集合不一致")
  }
  meta <- meta[rownames(auc), , drop = FALSE]

  organs <- unlist(cfg$parameters$organ_order)
  if (!setequal(unique(as.character(meta$organ)), organs)) {
    stop("metadata 的 organ 取值必须恰好是配置中的八个器官。实际：",
         paste(sort(unique(as.character(meta$organ))), collapse = ", "))
  }
  meta$organ <- factor(as.character(meta$organ), levels = organs)

  expected_counts <- cfg$parameters$expected_organ_counts
  if (!is.null(expected_counts)) {
    actual <- as.integer(table(meta$organ))
    names(actual) <- levels(meta$organ)
    for (org in names(actual)) {
      exp_n <- as.integer(expected_counts[[org]])
      if (!is.null(exp_n) && actual[[org]] != exp_n) {
        stop("器官 ", org, " 的 metacell 数为 ", actual[[org]], "，期望 ", exp_n)
      }
    }
  }

  if (any(is.na(meta$replicate) | !nzchar(trimws(as.character(meta$replicate))))) {
    stop("replicate 含空值或 NA，拒绝继续。")
  }
  meta$replicate <- factor(as.character(meta$replicate))

  meta <- add_cell_type_group(meta, unknown_label)
  n_unknown <- sum(meta$is_unknown)
  if (n_unknown != expected_n_unknown) {
    stop("is_unknown_cell_type 标记的 metacell 为 ", n_unknown,
         " 个，期望 ", expected_n_unknown, "。拒绝在计数不符时继续。")
  }
  if (sum(meta$cell_type_group == unknown_label) != n_unknown) {
    stop("Unknown 分组成员数与 is_unknown_cell_type 计数不一致。")
  }

  summary_path <- cfg$inputs$summary
  if (!null_or_empty(summary_path)) {
    if (!file.exists(summary_path) || file.info(summary_path)$size == 0) {
      stop("07 汇总表不存在或为空：", summary_path)
    }
    summary <- read.delim(summary_path, check.names = FALSE, stringsAsFactors = FALSE)
    if (!("regulon" %in% names(summary))) stop("汇总表缺少 regulon 列")
    if (!setequal(colnames(auc), summary$regulon)) {
      stop("AUCell 列名与 07 汇总表 regulon 列不一致")
    }
  }

  list(auc = auc, meta = meta, unknown_label = unknown_label, n_unknown = n_unknown)
}

write_run_info <- function(path, info) {
  write.table(info, path, sep = "\t", row.names = FALSE, quote = FALSE)
}

save_pdf_png <- function(file_stub, plot_fun, width, height, dpi = 300) {
  grDevices::pdf(paste0(file_stub, ".pdf"), width = width, height = height)
  plot_fun()
  grDevices::dev.off()
  grDevices::png(paste0(file_stub, ".png"), width = width, height = height, units = "in", res = dpi)
  plot_fun()
  grDevices::dev.off()
}

# 数值稳定性：识别零方差 regulon（含全程为 0）。用 max == min，不设近零阈值，不写死基因名。
# 这些 regulon 必须保留在结果表中并单独记账；仅在缩放、Pearson 相关、以及会因 NA 崩溃的作图中排除。
zero_variance_flag <- function(auc) {
  apply(auc, 2, function(x) (max(x) - min(x)) == 0)
}

regulon_variance_flags <- function(auc) {
  flag <- unname(zero_variance_flag(auc))
  data.frame(
    regulon = colnames(auc),
    min_auc = as.numeric(apply(auc, 2, min)),
    max_auc = as.numeric(apply(auc, 2, max)),
    sd_auc = as.numeric(apply(auc, 2, stats::sd)),
    zero_variance = flag,
    all_zero = unname(apply(auc, 2, function(x) all(x == 0))),
    stringsAsFactors = FALSE
  )
}

write_zero_variance_account <- function(out_dir, auc) {
  tab <- regulon_variance_flags(auc)
  write.table(tab, file.path(out_dir, "regulon_variance_flags.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
  write.table(tab[tab$zero_variance, , drop = FALSE],
              file.path(out_dir, "zero_variance_regulons.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
  tab
}

# 把在非零方差子集上算得的方阵嵌回全部 regulon，零方差行列为 NA，不删行。
expand_square_with_na <- function(mat, all_names) {
  out <- matrix(NA_real_, length(all_names), length(all_names),
                dimnames = list(all_names, all_names))
  out[rownames(mat), colnames(mat)] <- mat
  out
}
