# 方差分解：忠实移植参照 R/variance_decompose.R 的 LMM 方法。
# 模型：expression ~ (1|var1) + (1|var2) + ... ，lme4::lmer(..., REML = TRUE)。
# 仅去掉 magrittr/dplyr 依赖，改为 base R 整理表；统计计算与参照相同。
# 公式与 REML 不变。零方差 regulon 不拟合，status=ZERO_VARIANCE，分量为 NA；
# 拟合后若分量非有限则 status=NONFINITE，不得标为 OK。FAIL 仍为 -1。

VarDecompose <- function(data, meta.data, vd.vars, genes = "all", cores = -1) {
  if (missing(data) || missing(meta.data) || missing(vd.vars)) {
    stop("Must provide 'data', 'meta.data', and 'vd.vars'.")
  }
  if (is.null(colnames(meta.data)) || is.null(rownames(meta.data))) {
    stop("The row and column names of 'meta.data' should be provided.")
  }
  if (is.null(colnames(data)) || is.null(rownames(data))) {
    stop("The row and column names of 'data' should be provided.")
  }
  if (!all(rownames(data) == rownames(meta.data))) {
    stop("The row names of 'data' and 'meta.data' should be matched.")
  }
  if (!all(vd.vars %in% colnames(meta.data))) {
    vd.vars.404 <- setdiff(vd.vars, colnames(meta.data))
    stop(paste("vd.vars:", paste(vd.vars.404, collapse = ", "), "is(are) not found in 'meta.data'"))
  }
  if (length(genes) == 1) {
    if (identical(genes, "all")) {
      genes <- colnames(data)
    } else {
      stop("'genes' should be 'all' or a vector.")
    }
  } else {
    genes.404 <- setdiff(genes, colnames(data))
    if (length(genes.404) > 0) {
      warning(paste(length(genes.404), "gene(s) are not found in 'data'."))
      genes <- setdiff(genes, genes.404)
    }
  }
  cores <- ifelse(cores > 0, cores, parallel::detectCores())
  vd.vars.str <- sapply(vd.vars, function(xx) sprintf("(1|%s)", xx))
  modelFormulaStr <- paste("expression ~", paste(vd.vars.str, collapse = "+"))
  data.use <- cbind(as.data.frame(data[, genes, drop = FALSE], check.names = FALSE), meta.data)

  n_comp <- length(vd.vars) + 1L
  vd.res <- do.call(rbind, parallel::mclapply(genes, function(genename) {
    data.model <- data.use[, c(vd.vars, genename)]
    colnames(data.model) <- c(vd.vars, "expression")
    expr <- data.model$expression
    # 零方差（含全 0）：不强行拟合 LMM，不把 NaN 标成 OK。分量记为 NA，不是 FAIL 的 -1。
    if ((max(expr) - min(expr)) == 0) {
      res.tmp <- c("ZERO_VARIANCE", rep(NA_real_, n_comp))
    } else {
      res.tmp <- tryCatch({
        model <- suppressWarnings(lme4::lmer(
          stats::as.formula(modelFormulaStr),
          data = data.model, REML = TRUE, verbose = FALSE
        ))
        results <- as.data.frame(lme4::VarCorr(model))
        rownames(results) <- results$grp
        results <- results[c(vd.vars, "Residual"), ]
        frac.var <- results$vcov / sum(results$vcov)
        if (any(!is.finite(frac.var))) {
          c("NONFINITE", frac.var)
        } else {
          c("OK", frac.var)
        }
      }, error = function(e) {
        print(e)
        c("FAIL", rep(-1, n_comp))
      })
    }
    names(res.tmp) <- c("status", vd.vars, "residual")
    as.data.frame(as.list(res.tmp), stringsAsFactors = FALSE)
  }, mc.cores = cores))

  rownames(vd.res) <- genes
  vd.res <- as.data.frame(vd.res, stringsAsFactors = FALSE)
  vd.res <- cbind(gene = genes, vd.res, stringsAsFactors = FALSE)
  for (i in 3:ncol(vd.res)) {
    vd.res[[i]] <- as.numeric(vd.res[[i]])
  }
  vd.res
}
