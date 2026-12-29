# 58B 独立复检。重新按 ID 读入数据，用 theta 和 logLik 核算比例、REML 和警告。
suppressPackageStartupMessages(library(lme4))
args <- commandArgs(TRUE)
if (length(args) != 2 || !args[1] %in% c("labels","samples","nested","no_flag") ||
    !grepl("^[A-Za-z0-9_-]+$", args[2])) stop("用法 check_fit.R 设计名 运行名")
kind <- args[1]
path <- file.path("08_sample_audit/step58/fits", kind, args[2], "fits.tsv")
tab <- read.delim(path, quote = "")
old <- read.delim("06_downstream/variance/rice/variance.tsv")
a <- read.csv("04_network/aucell/rice/auc.csv", row.names = "Cell", check.names = FALSE, quote = "")
m <- read.delim("03_expression/metacells/rice/metacells.tsv", row.names = "metacell_id")
src <- read.delim("08_sample_audit/sources/rice/samples.tsv", row.names = "sample")
stopifnot(identical(dim(a), c(3522L,140L)), identical(names(a), old$regulon),
          setequal(rownames(a), rownames(m)), all(is.finite(as.matrix(a))),
          all(m$organ == src[m$sample, "organ"]), all(m$replicate == src[m$sample, "replicate"]),
          all(m$sample == paste(m$organ, m$replicate, sep = "_")))
m <- m[rownames(a), ]
m$organ <- factor(m$organ, c("Culm","Flag_Leaf","Leaf","Root","SAM","Tiller_Bud","SP","Spikelet"))
types <- sort(unique(m$cell_type[!m$is_unknown_cell_type]))
m$cell_group <- factor(ifelse(m$is_unknown_cell_type, "Unknown", m$cell_type), c(types,"Unknown"))
if (kind == "no_flag") m <- droplevels(m[m$organ != "Flag_Leaf", ])
m$within_type <- interaction(m$organ, m$cell_group, drop = TRUE)

type <- if (kind == "nested") "within_type" else "cell_group"
unit <- if (kind == "labels") "replicate" else "sample"
groups <- c("organ", type, unit)
model <- reformulate(paste0("(1|", groups, ")"), response = "score")
methods <- if (kind %in% c("labels","samples")) c("default","bobyqa") else "bobyqa"
stopifnot(nrow(tab) == ncol(a) * length(methods), all(tab$design == kind), all(tab$n_mc == nrow(m)),
          all(tab$type_term == type), all(tab$unit_term == unit), all(tab$units == length(unique(m[[unit]]))),
          setequal(tab$method, methods), !anyDuplicated(tab[c("regulon","method")]),
          setequal(tab$regulon, names(a)))
cols <- c("organ", "cell_type", "unit", "residual")
check_row <- function(i) {
  z <- tab[i, ]
  m$score <- a[rownames(m), z$regulon]
  frac <- as.numeric(z[cols])
  if (diff(range(m$score)) == 0) {
    stopifnot(z$status == "CONSTANT", all(is.na(frac)), z$boundary == "none", z$diagnostic == "none",
              all(is.na(z[c("code_ok","singular","max_grad","reml","opt_code","lme4_code")])))
    return(TRUE)
  }
  ctl <- if (z$method == "default") lmerControl() else
    lmerControl(optimizer = "bobyqa", optCtrl = list(rhoend = 1e-9, maxfun = 200000), calc.derivs = TRUE)
  fit <- suppressMessages(lmer(model, m, control = ctl, REML = TRUE))
  theta <- getME(fit, "theta")
  names(theta) <- sub("[.].*", "", names(theta))
  ratio <- c(theta[groups]^2, 1)
  boundary <- groups[theta[groups] < 1e-4]
  diag <- fit@optinfo$conv
  ok <- diag$opt == 0 && is.null(diag$lme4$code)
  status <- if (!ok) "WARNING" else if (length(boundary)) "BOUNDARY" else "REGULAR"
  reason <- if (length(boundary)) paste(boundary, collapse = "+") else "none"
  msg <- if (length(diag$lme4$messages)) paste(diag$lme4$messages, collapse = " | ") else "none"
  stopifnot(z$status == status, z$singular == (length(boundary) > 0), z$boundary == reason,
            z$code_ok == ok, z$opt_code == diag$opt, z$lme4_code == c(diag$lme4$code, 0)[1],
            z$diagnostic == gsub("[\t\r\n]+", " ", msg),
            abs(z$reml + 2 * as.numeric(logLik(fit))) < 1e-7,
            all(frac >= 0), abs(sum(frac) - 1) < 1e-10, max(abs(frac - ratio/sum(ratio))) < 1e-7)
  if (length(boundary)) {
    stopifnot(is.na(z$max_grad))
  } else {
    h <- fit@optinfo$derivs
    scaled <- backsolve(chol(h$Hessian), h$gradient)
    test <- max(pmin(abs(h$gradient), abs(scaled)))
    stopifnot(abs(test - z$max_grad) < 1e-7, (test > 0.002) == !ok)
  }
  TRUE
}
checked <- parallel::mclapply(seq_len(nrow(tab)), check_row, mc.cores = 4)
if (!all(vapply(checked, identical, logical(1), TRUE))) stop("复拟不符，请检查子进程日志。")
if (kind == "labels") {
  z <- tab[tab$method == "default", ]
  z <- z[match(old$regulon, z$regulon), ]
  stopifnot(identical(z$singular, old$singular), identical(z$code_ok, old$converged),
            identical(z$status == "CONSTANT", old$status == "ZERO_VARIANCE"),
            sum(z$singular, na.rm = TRUE) == 77, sum(!z$code_ok, na.rm = TRUE) == 7)
  for (i in 1:4) stopifnot(isTRUE(all.equal(z[[cols[i]]], old[[4+i]], tolerance = 1e-6)))
}
cat("PASS 58B independent R", kind, nrow(tab), "rows including", sum(tab$status == "WARNING"),
    "documented warnings\n")
