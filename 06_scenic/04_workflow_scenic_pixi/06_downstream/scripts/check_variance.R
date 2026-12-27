# 第 38 步。另行拟合随机截距模型，用各项标准差的平方核对比例和拟合标记。
source("06_downstream/scripts/io.R")
args <- commandArgs(TRUE)
if (length(args) != 3L) stop("用法：check_variance.R auc.csv metacells.tsv 输出目录")
dat <- read_activity(args[1], args[2])
tab <- read.delim(file.path(args[3], "variance.tsv"), quote = "", check.names = FALSE)
stopifnot(identical(tab$regulon, colnames(dat$auc)), all(tab$status %in% c("OK", "ZERO_VARIANCE")))
groups <- dat$meta
for (j in seq_len(nrow(tab))) {
  groups$score <- dat$auc[, j]
  parts <- c("organ", "cell_type", "replicate", "residual")
  f <- as.numeric(tab[j, parts])
  if (length(unique(groups$score)) == 1) {
    stopifnot(tab$status[j] == "ZERO_VARIANCE", all(is.na(f)), is.na(tab$singular[j]), is.na(tab$converged[j]))
    next
  }
  fit <- suppressMessages(lme4::lmer(score ~ (1|organ) + (1|cell_group) + (1|replicate),
                                     data = groups, REML = TRUE))
  sd <- vapply(lme4::VarCorr(fit), function(x) unname(attr(x, "stddev")[1]), numeric(1))
  v <- c(sd[c("organ", "cell_group", "replicate")], sigma(fit))^2
  converged <- fit@optinfo$conv$opt == 0 && is.null(fit@optinfo$conv$lme4$code)
  if (tab$status[j] != "OK" || any(!is.finite(f)) || min(f) < 0 || abs(sum(f) - 1) > 1e-9 ||
      max(abs(v / sum(v) - f)) > 1e-6 || tab$singular[j] != lme4::isSingular(fit) ||
      tab$converged[j] != converged) stop("模型结果或标记不符 ", tab$regulon[j])
}
check_plots(args[3], c("variance", "replicate", "distribution"))
cat("PASS  38  models", sum(tab$status == "OK"), " constant", sum(tab$status == "ZERO_VARIANCE"),
    " singular", sum(tab$singular, na.rm = TRUE), " nonconverged", sum(!tab$converged, na.rm = TRUE), "\n")
