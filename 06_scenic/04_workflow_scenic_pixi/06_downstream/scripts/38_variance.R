# 第 38 步。每个 regulon 单独做 REML 方差分解。各 metacell 等权。
source("06_downstream/scripts/io.R")
source("06_downstream/scripts/figures.R")
args <- commandArgs(TRUE)
if (length(args) != 3L) stop("用法：38_variance.R auc.csv metacells.tsv 输出目录")
out <- args[3]
require_new(out)
dat <- read_activity(args[1], args[2])
a <- dat$auc
meta <- dat$meta
if (nlevels(meta$organ) < 2 || nlevels(meta$cell_group) < 2 || length(unique(meta$replicate)) < 2)
  stop("器官、细胞类型和重复编号各自至少需要两个水平。")
parts <- c("organ", "cell_group", "replicate", "Residual")

fit_one <- function(j) {
  meta$y <- a[, j]
  row <- data.frame(regulon = colnames(a)[j], status = "ZERO_VARIANCE", singular = NA,
                    converged = NA, organ = NA_real_, cell_type = NA_real_,
                    replicate = NA_real_, residual = NA_real_)
  if (max(meta$y) == min(meta$y)) return(row)
  fit <- tryCatch(suppressMessages(lme4::lmer(
    y ~ (1 | organ) + (1 | cell_group) + (1 | replicate), data = meta, REML = TRUE)),
    error = function(e) e)
  if (inherits(fit, "error")) {
    message(row$regulon, " ", conditionMessage(fit))
    row$status <- "FAIL"
    row[5:8] <- -1
    return(row)
  }
  v <- as.data.frame(lme4::VarCorr(fit))
  variances <- v$vcov[match(parts, v$grp)]
  frac <- variances / sum(variances)
  row$status <- if (all(is.finite(frac))) "OK" else "NONFINITE"
  row$singular <- lme4::isSingular(fit)
  row$converged <- fit@optinfo$conv$opt == 0 && is.null(fit@optinfo$conv$lme4$code)
  row[5:8] <- as.list(frac)
  row
}

fits <- parallel::mclapply(seq_len(ncol(a)), fit_one, mc.cores = 4)
if (!all(vapply(fits, is.data.frame, logical(1)))) stop("方差分解子进程未返回结果。")
tab <- do.call(rbind, fits)
valid <- tab[tab$status == "OK", ]
if (!nrow(valid)) stop("没有可展示的有效模型。")
valid$fit <- ifelse(!valid$converged, "Check convergence",
                    ifelse(valid$singular, "Singular", "Regular"))
fit_colors <- c(Regular = "#147975", Singular = "#B04D30", "Check convergence" = "#80568B")
p <- ggplot(valid, aes(organ, cell_type, colour = fit)) +
  geom_abline(intercept = 0, slope = 1, linetype = 2, colour = "#94A1AA") +
  geom_point(size = 2.4, alpha = 0.8) + coord_fixed(xlim = c(0, 1), ylim = c(0, 1)) +
  scale_colour_manual(values = fit_colors) +
  labs(title = "Variance in regulon activity", subtitle = "Random intercepts for organ, cell type and replicate label",
       x = "Organ fraction", y = "Cell-type fraction", colour = "Model",
       caption = "Each point is a regulon. Variance fractions describe this sample design.") + paper()
save_result(out, function(d) {
  write_tsv(tab, file.path(d, "variance.tsv"))
  save_panel(p, d, "variance", 8, 6.8)
  # 重复标签的分量常接近 0。两轴用百分比，纵轴从零开始并按实际范围展开。
  replicate_plot <- ggplot(valid, aes(100 * organ, 100 * replicate, colour = fit)) +
    geom_hline(yintercept = 0, linewidth = 0.4, colour = "#94A1AA") +
    geom_point(size = 2.4, alpha = 0.8) + expand_limits(x = c(0, 100), y = 0) +
    scale_colour_manual(values = fit_colors) +
    labs(title = "Variance attributed to replicate labels", subtitle = "Axes use different scales",
         x = "Organ variance (%)", y = "Replicate variance (%)", colour = "Model",
         caption = "Percent of total variance in each regulon. Repeated labels can be shared across organs.") + paper()
  save_panel(replicate_plot, d, "replicate", 8, 6.8)
  # 经验分布保留零边界的跳跃，避免核密度延伸到 0 与 1 之外。
  long <- stack(valid[c("organ", "cell_type", "replicate", "residual")])
  dist <- ggplot(long, aes(values, colour = ind)) +
    stat_ecdf(linewidth = 0.85) + coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    scale_colour_manual(values = palette_for(levels(long$ind))) +
    labs(title = "Variance fractions across regulons", x = "Fraction of variance",
         subtitle = "All finite fits, including singular fits and convergence warnings",
         y = "Cumulative fraction of regulons", colour = NULL) + paper()
  save_panel(dist, d, "distribution", 8.8, 5.5)
})
print(table(tab$status))
