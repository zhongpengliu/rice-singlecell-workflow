# 本文件只放输入边界/来源记录/新文件保护；主要分析按案例在主脚本逐段执行。

assert_new <- function(paths) {
  links <- Sys.readlink(paths)
  if (any(file.exists(paths)) || any(!is.na(links) & nzchar(links))) {
    stop("拒绝覆盖已有文件或链接：", paste(paths, collapse = ", "))
  }
  invisible(paths)
}

source_sha256 <- function(path) {
  if (!file.exists(path) || dir.exists(path)) stop("缺少普通输入文件：", path)
  digest::digest(file = path, algo = "sha256", serialize = FALSE)
}

check_gmt_source <- function(path, allow.standalone = FALSE) {
  if (!file.exists(path) || is.na(file.info(path)$size) || file.info(path)$size <= 0) {
    stop("09 GMT尚不存在或为空；此案例不生成ctx/GMT，也不伪造完成标志。")
  }
  path <- normalizePath(path, mustWork = TRUE)
  manifest <- file.path(dirname(path), "_SUCCESS.json")
  gmt.hash <- source_sha256(path)
  if (file.exists(manifest)) {
    m <- jsonlite::fromJSON(manifest, simplifyVector = FALSE)
    if (!identical(m$status, "complete") || !identical(m$stage, "09") ||
        !identical(m$files[[basename(path)]], gmt.hash)) {
      stop("09完成manifest与GMT不匹配；禁止消费失败/修改后的输出。")
    }
    policy <- file.path(dirname(path), "POLICY.txt")
    if (!file.exists(policy) || !identical(m$files[[basename(policy)]], source_sha256(policy))) {
      stop("09 POLICY缺失或与manifest不匹配。")
    }
    return(list(mode = "09_manifest_GMT_POLICY_verified", gmt_sha256 = gmt.hash,
                manifest_sha256 = source_sha256(manifest),
                policy_sha256 = source_sha256(policy),
                run_id = m$run_id, config_sha256 = m$config_sha256))
  }
  if (!isTRUE(allow.standalone)) {
    stop("GMT无09 manifest。若确为人工审查的独立导出，明确设置allow.standalone.gmt=TRUE；不是补造_SUCCESS。")
  }
  warning("仅记录人工选择的独立GMT来源；未验证workflow完成链。")
  list(mode = "explicitly_reviewed_standalone_GMT", gmt_sha256 = gmt.hash)
}

new_case_dir <- function(project.dir, label) {
  if (length(label) != 1L || !grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", label)) {
    stop("run.label只能包含字母数字、_、-、.，且不能是相对路径。")
  }
  parent <- file.path(project.dir, "results", "15_rstudio_case_after_scenic")
  if (!dir.exists(parent) && !dir.create(parent, recursive = TRUE)) stop("无法建立新结果父目录。")
  parent <- normalizePath(parent, mustWork = TRUE)
  if (!startsWith(paste0(parent, "/"), paste0(normalizePath(project.dir), "/"))) {
    stop("结果父目录逃出新项目，拒绝写入。")
  }
  out <- file.path(parent, label)
  assert_new(out)
  if (!dir.create(out)) stop("不能排他创建结果目录；换一个run.label。")
  writeLines("INCOMPLETE: interactive case; not canonical workflow output.",
             file.path(out, "INCOMPLETE.txt"))
  out
}

check_embedding_input <- function(mat, label) {
  if (nrow(mat) < 3L || ncol(mat) < 4L || any(!is.finite(mat))) {
    stop(label, "需要至少3个有效feature、4个细胞且无NA/Inf。评分已保留时可独立审查，不能补造降维。")
  }
  if (any(apply(mat, 2L, stats::sd) <= 0)) {
    stop(label, "存在跨feature平凡/常数细胞，correlation距离无定义；不加抖动或补0。")
  }
  invisible(TRUE)
}
