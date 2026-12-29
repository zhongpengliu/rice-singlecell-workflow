# 58C 独立复检。按方差比自己找边界，并用 Nelder-Mead 重新估计剩余项。
suppressPackageStartupMessages(library(lme4))
run <- commandArgs(TRUE)
if (length(run) != 1 || !grepl("^[A-Za-z0-9_-]+$", run)) stop("用法 check_boundary.R 运行名")
root <- "08_sample_audit/step58"
a <- read.csv("04_network/aucell/rice/auc.csv", row.names = 1, check.names = FALSE)
m <- read.delim("03_expression/metacells/rice/metacells.tsv", row.names = 1)
m$type <- ifelse(m$is_unknown_cell_type, "Unknown", m$cell_type)
stopifnot(nrow(m) == 3522, setequal(rownames(a), rownames(m)))
f <- read.delim(file.path(root, "fits/samples", run, "fits.tsv"), quote = "")
z <- read.delim(file.path(root, "boundary", run, "boundary.tsv"))
f <- subset(f, method == "bobyqa" & !is.na(residual))
hit <- sqrt(f$unit / f$residual) < 1e-4
stopifnot(nrow(f) == 139, all(hit == (f$status == "BOUNDARY")), !anyDuplicated(z$regulon),
          nrow(z) == 71, setequal(z$regulon, f$regulon[hit]), all(z$sample == 0))
f <- f[match(z$regulon, f$regulon), ]
ctl <- lmerControl(optimizer = "Nelder_Mead",
                   optCtrl = list(FtolAbs = 1e-10, XtolRel = 1e-9, maxfun = 200000))
for (i in seq_len(nrow(z))) {
  m$score <- a[rownames(m), z$regulon[i]]
  both <- f$cell_type[i] / f$residual[i] < 1e-8
  fit <- if (both) lmer(score ~ (1|organ), m, control = ctl) else
    lmer(score ~ (1|type) + (1|organ), m, control = ctl)
  s <- getME(fit, "theta")
  names(s) <- sub("[.].*", "", names(s))
  v <- c(s["organ"]^2, if (both) 0 else s["type"]^2, 0, 1)
  obs <- as.numeric(z[i, c("organ","cell_type","sample","residual")])
  base <- as.numeric(f[i, c("organ","cell_type","unit","residual")])
  stopifnot(z$fixed_zero[i] == (if (both) "cell_group+sample" else "sample"),
            isREML(fit), !isSingular(fit), fit@optinfo$conv$opt == 0, is.null(fit@optinfo$conv$lme4$code),
            all(obs >= 0), abs(sum(obs)-1) < 1e-10, max(abs(obs - v/sum(v))) < 1e-4,
            abs(max(abs(obs-base)) - z$max_fraction_change[i]) < 1e-10,
            abs(-2*as.numeric(logLik(fit)) - f$reml[i] - z$delta_reml[i]) < 1e-5,
            abs(z$delta_reml[i]) < 1e-5, z$max_fraction_change[i] < 1e-4)
}
cat("PASS 58C independent", nrow(z), "boundary cases, fixed sample and type",
    sum(z$fixed_zero == "cell_group+sample"), "\n")
