# 功能：对 metacell RAS 做线性混合模型方差分解。
# 方法跟随教学课 scripts/04_ifnb_induced_tfs.R 调用的 R/variance_decompose.R：
#   expression ~ (1|organ) + (1|cell_type) + (1|replicate)，REML = TRUE。
# 细胞类型使用 cell_type_group（unknown 单列），全部 3520 个 metacell 都进入模型。
# 不套用教学课图上的 0.15 / 0.25 / 0.4 切值，不作自动“显著 regulon”标注。
# 零方差 regulon（数据检测，不写死名字）保留在 133 行表中并记账；不拟合 LMM，
# status=ZERO_VARIANCE，分量 NA，不得标为 OK。作图只用有限分量的 OK 行。
# 运行：Rscript 本脚本的绝对路径 config.yaml的绝对路径

source_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(source_dir, "00_common_run01.R"))
source(file.path(source_dir, "R/variance_decompose.R"))
require_packages(c("yaml", "ggplot2", "lme4"))

cfg <- yaml::read_yaml(commandArgs(trailingOnly = TRUE)[1])
OUT <- cfg$outputs$variance_decomposition
stop_if_output_exists(OUT)
dat <- read_auc_and_meta(cfg)
auc <- dat$auc
meta <- dat$meta

vd.vars <- unlist(cfg$parameters$vd_vars)
if (is.null(vd.vars) || !length(vd.vars)) {
  stop("config parameters.vd_vars 不能为空")
}
# 配置里的 cell_type 对应已单列 unknown 的 cell_type_group，避免 57 个 unknown 并入其它类型。
vd.vars.internal <- vd.vars
vd.vars.internal[vd.vars.internal == "cell_type"] <- "cell_type_group"
if (!all(vd.vars.internal %in% names(meta))) {
  stop("方差分解变量在 metadata 中找不到：",
       paste(setdiff(vd.vars.internal, names(meta)), collapse = ", "))
}
if (!("replicate" %in% vd.vars)) {
  stop("已确认 replicate 必须纳入计算，但 config 的 vd_vars 中没有 replicate。")
}

cores <- as.integer(cfg$parameters$vd_cores)
if (is.na(cores) || cores < 1) cores <- 1

meta_vd <- meta[, vd.vars.internal, drop = FALSE]
names(meta_vd) <- vd.vars
# 随机截距项按因子进入模型（与参照把 Seurat meta.data 列直接交给 lmer 的用法一致）。
for (vv in vd.vars) meta_vd[[vv]] <- factor(meta_vd[[vv]])

zv <- zero_variance_flag(auc)
n_zero_variance <- sum(zv)

ras.data <- as.data.frame(auc, check.names = FALSE)
vd.res <- VarDecompose(
  data = ras.data,
  meta.data = meta_vd,
  vd.vars = vd.vars,
  genes = "all",
  cores = cores
)

# 与 flags 交叉核对：数据检出的零方差必须全部记为 ZERO_VARIANCE，且不得标成 OK。
zv_names <- colnames(auc)[zv]
status_zv <- vd.res$status[match(zv_names, vd.res$gene)]
if (n_zero_variance > 0 && !identical(as.character(status_zv), rep("ZERO_VARIANCE", n_zero_variance))) {
  stop("零方差 regulon 的 status 必须是 ZERO_VARIANCE，实际：",
       paste(sprintf("%s=%s", zv_names, status_zv), collapse = ", "))
}
if (any(vd.res$status == "OK" & vd.res$gene %in% zv_names)) {
  stop("零方差 regulon 被标成 OK，拒绝写出。")
}

comp_cols <- c(vd.vars, "residual")
finite_ok <- vd.res$status == "OK" &
  apply(vd.res[, comp_cols, drop = FALSE], 1, function(x) all(is.finite(as.numeric(x))))
n_ok <- sum(vd.res$status == "OK")
n_fail <- sum(vd.res$status == "FAIL")
n_nonfinite <- sum(vd.res$status == "NONFINITE")
n_status_zv <- sum(vd.res$status == "ZERO_VARIANCE")
n_plotted <- sum(finite_ok)
if (n_fail > 0) {
  warning("有 ", n_fail, " 个 regulon 的 LMM 失败，结果中 status=FAIL 且分量为 -1，请查看表。")
}
if (n_nonfinite > 0) {
  warning("有 ", n_nonfinite, " 个 regulon 的 LMM 分量非有限，status=NONFINITE，未标为 OK。")
}

TMP <- make_tmp_dir(OUT)
zv_tab <- write_zero_variance_account(TMP, auc)
# 表头用 gene 与参照函数一致；同时写一列 regulon，便于与 07 汇总对照。
out_tab <- vd.res
out_tab$regulon <- out_tab$gene
out_tab$zero_variance <- out_tab$gene %in% zv_names
out_tab$used_in_lmm <- out_tab$status != "ZERO_VARIANCE"
write.table(out_tab, file.path(TMP, "VD_res.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

ok <- vd.res[finite_ok, , drop = FALSE]
theme_sc <- ggplot2::theme_bw(base_size = 13) +
  ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                 plot.caption = ggplot2::element_text(hjust = 0, size = 8))
caption <- paste0(
  "LMM random intercepts: ", paste(vd.vars, collapse = " + "),
  ". REML=TRUE. No dataset-specific cutoffs. Unknown cell types listed separately. ",
  "n_OK=", n_ok, "; n_ZERO_VARIANCE=", n_status_zv,
  "; n_FAIL=", n_fail, "; n_NONFINITE=", n_nonfinite,
  "; n_plotted=", n_plotted, "."
)

if (nrow(ok) > 0) {
  save_pdf_png(file.path(TMP, "01_vd_organ_vs_cell_type"), function() {
    print(
      ggplot2::ggplot(ok, ggplot2::aes(organ, cell_type)) +
        ggplot2::geom_point(size = 2, color = "#2166AC", alpha = 0.85) +
        ggplot2::labs(
          title = "Variance decomposition of regulon AUC",
          x = "Fraction of variance by organ",
          y = "Fraction of variance by cell type",
          caption = caption
        ) + theme_sc
    )
  }, width = 6.5, height = 6)

  save_pdf_png(file.path(TMP, "02_vd_organ_vs_replicate"), function() {
    print(
      ggplot2::ggplot(ok, ggplot2::aes(organ, replicate)) +
        ggplot2::geom_point(size = 2, color = "#2166AC", alpha = 0.85) +
        ggplot2::labs(
          title = "Variance decomposition of regulon AUC",
          x = "Fraction of variance by organ",
          y = "Fraction of variance by replicate",
          caption = caption
        ) + theme_sc
    )
  }, width = 6.5, height = 6)

  long <- data.frame(
    regulon = rep(ok$gene, 4),
    component = factor(rep(c("organ", "cell_type", "replicate", "residual"), each = nrow(ok)),
                       levels = c("organ", "cell_type", "replicate", "residual")),
    fraction = c(ok$organ, ok$cell_type, ok$replicate, ok$residual),
    stringsAsFactors = FALSE
  )
  save_pdf_png(file.path(TMP, "03_vd_component_density"), function() {
    print(
      ggplot2::ggplot(long, ggplot2::aes(fraction, color = component, fill = component)) +
        ggplot2::geom_density(alpha = 0.15) +
        ggplot2::labs(
          title = "Distribution of variance fractions across regulons",
          x = "Fraction of variance", y = "Density",
          caption = caption
        ) + theme_sc
    )
  }, width = 7.5, height = 5)
}

# 记录因子水平数，便于判断器官与重复的嵌套（每器官 2 个重复），公式仍用参照的加性 (1|var)。
level_counts <- data.frame(
  variable = vd.vars,
  n_levels = vapply(vd.vars, function(vv) nlevels(meta_vd[[vv]]), integer(1)),
  stringsAsFactors = FALSE
)
write.table(level_counts, file.path(TMP, "vd_factor_levels.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

info <- data.frame(
  run_tag = cfg$parameters$run_tag,
  n_metacells = nrow(auc),
  n_regulons = ncol(auc),
  n_zero_variance = n_zero_variance,
  n_regulons_fitted = ncol(auc) - n_zero_variance,
  n_OK = n_ok,
  n_ZERO_VARIANCE = n_status_zv,
  n_FAIL = n_fail,
  n_NONFINITE = n_nonfinite,
  n_plotted = n_plotted,
  zero_variance_excluded_from = "lmm_fit_and_plots_only",
  n_unknown = dat$n_unknown,
  vd_vars = paste(vd.vars, collapse = ","),
  vd_formula = paste("expression ~", paste(sprintf("(1|%s)", vd.vars), collapse = " + ")),
  reml = TRUE,
  vd_cores = cores,
  host = Sys.info()[["nodename"]],
  auc = cfg$inputs$auc,
  auc_md5 = unname(tools::md5sum(cfg$inputs$auc)),
  metadata = cfg$inputs$metadata,
  metadata_md5 = unname(tools::md5sum(cfg$inputs$metadata)),
  stringsAsFactors = FALSE
)
write_run_info(file.path(TMP, "run_info.txt"), info)
finalize_output_dir(TMP, OUT)
cat("完成：", OUT,
    "\n查看 VD_res.tsv 与散点图。n_OK=", n_ok,
    " n_ZERO_VARIANCE=", n_status_zv,
    " n_FAIL=", n_fail, " n_plotted=", n_plotted, "\n", sep = "")
