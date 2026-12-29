# 58C。只对 samples / bobyqa 命中边界的行检查其余分量，绝不回填主模型。
suppressPackageStartupMessages(library(lme4))
source("08_sample_audit/step58/scripts/read_rice.R")
run <- commandArgs(TRUE)
if (length(run) != 1 || !grepl("^[A-Za-z0-9_-]+$", run)) stop("用法 58c_boundary.R 运行名")
root <- "08_sample_audit/step58"
out <- file.path(root, "boundary", run)
require_new(out)
d <- read_rice()
m <- d$meta
all_fits <- read.delim(file.path(root, "fits/samples", run, "fits.tsv"), quote = "")
main <- subset(all_fits, method == "bobyqa")
stopifnot(identical(main$regulon, colnames(d$auc)), all(main$unit_term == "sample"),
          all(main$status %in% c("REGULAR","BOUNDARY","CONSTANT")))
b <- subset(main, status == "BOUNDARY")
stopifnot(nrow(b) > 0, all(b$boundary %in% c("sample", "cell_group+sample")))

check_zero <- function(i) {
  m$score <- d$auc[, b$regulon[i]]
  keep_type <- b$boundary[i] == "sample"
  # 本批次只有这两种边界。缺少的方差项固定为零，重新估计剩余项。
  f <- if (keep_type) score ~ (1|organ) + (1|cell_group) else score ~ (1|organ)
  fit <- lmer(f, m, REML = TRUE, control = lmerControl(optimizer = "bobyqa",
              calc.derivs = TRUE, optCtrl = list(maxfun = 200000, rhoend = 1e-9)))
  v <- as.data.frame(VarCorr(fit))
  parts <- setNames(v$vcov, v$grp) / sum(v$vcov)
  frac <- unname(c(parts["organ"], if (keep_type) parts["cell_group"] else 0, 0, parts["Residual"]))
  full <- as.numeric(b[i, c("organ","cell_type","unit","residual")])
  stopifnot(fit@optinfo$conv$opt == 0, is.null(fit@optinfo$conv$lme4$code), !isSingular(fit))
  data.frame(regulon = b$regulon[i], fixed_zero = b$boundary[i],
             organ = frac[1], cell_type = frac[2], sample = frac[3], residual = frac[4],
             delta_reml = REMLcrit(fit) - b$reml[i], max_fraction_change = max(abs(frac - full)))
}
tab <- do.call(rbind, lapply(seq_len(nrow(b)), check_zero))
save_result(out, function(folder) write_tsv(tab, file.path(folder, "boundary.tsv")))
cat("PASS 58C  refit", nrow(tab), "max abs REML change", max(abs(tab$delta_reml)),
    "max fraction change", max(tab$max_fraction_change), "\n")
