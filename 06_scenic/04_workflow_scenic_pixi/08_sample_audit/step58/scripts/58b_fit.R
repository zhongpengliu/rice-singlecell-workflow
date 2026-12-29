# 58B。一次只跑一种设计，每个 Regulon 用原始 AUC、等权 metacell、REML。
suppressPackageStartupMessages(library(lme4))
source("08_sample_audit/step58/scripts/read_rice.R")
args <- commandArgs(TRUE)
if (length(args) != 2 || !args[1] %in% c("labels","samples","nested","no_flag") ||
    !grepl("^[A-Za-z0-9_-]+$", args[2])) stop("用法 58b_fit.R 设计名 运行名")
design <- args[1]
out <- file.path("08_sample_audit/step58/fits", design, args[2])
require_new(out)
d <- read_rice()
keep <- design != "no_flag" | d$meta$organ != "Flag_Leaf"
m <- droplevels(d$meta[keep, ])
a <- d$auc[keep, ]
m$within_type <- interaction(m$organ, m$cell_group, drop = TRUE)

# labels 复原第 38 步。samples 只改重复项。另两种设计仅做敏感性分析。
formula58 <- switch(design,
  labels  = y ~ (1 | organ) + (1 | cell_group) + (1 | replicate),
  nested  = y ~ (1 | organ) + (1 | within_type) + (1 | sample),
  y ~ (1 | organ) + (1 | cell_group) + (1 | sample))
terms58 <- c("organ", if (design == "nested") "within_type" else "cell_group",
             if (design == "labels") "replicate" else "sample", "Residual")
methods <- if (design %in% c("labels","samples")) c("default","bobyqa") else "bobyqa"
controls <- list(default = lmerControl(),
                 bobyqa = lmerControl(optimizer = "bobyqa", calc.derivs = TRUE,
                                       optCtrl = list(maxfun = 200000, rhoend = 1e-9)))

one <- function(j, method) {
  m$y <- a[, j]
  row <- data.frame(regulon = colnames(a)[j], design, method, n_mc = nrow(m),
                    type_term = terms58[2], unit_term = terms58[3],
                    units = length(unique(m[[terms58[3]]])), status = "CONSTANT",
                    singular = NA, code_ok = NA, boundary = "none", opt_code = NA_integer_,
                    lme4_code = NA_integer_, max_grad = NA_real_, reml = NA_real_,
                    organ = NA_real_, cell_type = NA_real_, unit = NA_real_, residual = NA_real_,
                    diagnostic = "none")
  if (diff(range(m$y)) == 0) return(row)

  # 保留警告内容。拟合异常会中止整张表的输出，不补零。
  warnings <- character()
  fit <- withCallingHandlers(
    suppressMessages(lmer(formula58, data = m, REML = TRUE, control = controls[[method]])),
    warning = function(w) warnings <<- c(warnings, conditionMessage(w)))
  info <- fit@optinfo
  v <- as.data.frame(VarCorr(fit))
  values <- v$vcov[match(terms58, v$grp)]
  stopifnot(all(is.finite(values)), all(values >= 0), values[4] > 0)
  row[c("organ","cell_type","unit","residual")] <- as.list(values / sum(values))
  row$reml <- REMLcrit(fit)
  row$opt_code <- info$conv$opt
  code <- info$conv$lme4$code
  row$lme4_code <- if (is.null(code)) 0L else code[1]
  row$code_ok <- row$opt_code == 0 && is.null(code)
  row$singular <- isSingular(fit, tol = 1e-4)
  hit <- sqrt(values[1:3] / values[4]) < 1e-4
  stopifnot(any(hit) == row$singular)
  if (any(hit)) row$boundary <- paste(terms58[1:3][hit], collapse = "+")

  # lme4 对边界解提前返回，不能把缺失的梯度诊断填成 0。
  if (!row$singular) {
    g <- info$derivs$gradient
    scaled <- tryCatch(solve(chol(info$derivs$Hessian), g), error = function(e) NA_real_)
    row$max_grad <- max(pmin(abs(g), abs(scaled)))
  }
  msg <- unique(c(info$conv$lme4$messages, warnings))
  if (length(msg)) row$diagnostic <- gsub("[\t\r\n]+", " ", paste(msg, collapse = " | "))
  row$status <- if (!row$code_ok || length(warnings)) "WARNING" else if (row$singular) "BOUNDARY" else "REGULAR"
  row
}

fit_regulon <- function(j) do.call(rbind, lapply(methods, function(method) one(j, method)))
rows <- parallel::mclapply(seq_len(ncol(a)), fit_regulon, mc.cores = 4)
if (!all(vapply(rows, is.data.frame, logical(1)))) stop("子进程拟合失败，请检查日志。")
tab <- do.call(rbind, rows)
if (design == "labels") {
  old <- read.delim("06_downstream/variance/rice/variance.tsv")
  z <- subset(tab, method == "default")
  stopifnot(identical(old$regulon, z$regulon), identical(old$singular, z$singular),
            identical(old$converged, z$code_ok), all((old$status == "ZERO_VARIANCE") == (z$status == "CONSTANT")),
            max(abs(as.matrix(old[5:8]) - as.matrix(z[c("organ","cell_type","unit","residual")])),
                na.rm = TRUE) < 1e-6)
}
save_result(out, function(folder) write_tsv(tab, file.path(folder, "fits.tsv")))
print(table(tab$method, tab$status))
cat("PASS 58B", design, "rows", nrow(tab), "  see boundary and diagnostic in fits.tsv\n")
