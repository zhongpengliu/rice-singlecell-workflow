# 第 35 步。每个 metacell 等权。输入 AUCell、列信息、输出目录。
source("06_downstream/scripts/io.R")
source("06_downstream/scripts/figures.R")
args <- commandArgs(TRUE)
if (length(args) != 3L) stop("用法：35_organ_activity.R auc.csv metacells.tsv 输出目录")
out <- args[3]
require_new(out)
dat <- read_activity(args[1], args[2])
a <- dat$auc
organ <- dat$meta$organ
if (nlevels(organ) < 2) stop("需要至少两个器官。")

# 行为 regulon，列为器官。只在选图时按器官均值的标准差排序。
means <- do.call(cbind, lapply(levels(organ), function(g) colMeans(a[organ == g, , drop = FALSE])))
dimnames(means) <- list(colnames(a), levels(organ))
s <- apply(means, 1, sd)
ranked <- names(s)[order(-s, names(s))]
ranked <- ranked[s[ranked] > 0]
if (!length(ranked)) stop("没有器官间均值不同的 regulon。")
selected <- head(ranked, 30)
raw <- means[selected, , drop = FALSE]
z <- t(scale(t(raw)))
show <- head(ranked, 6)
box <- data.frame(organ = rep(organ, length(show)),
                  regulon = factor(rep(show, each = nrow(a)), levels = show),
                  auc = c(a[, show, drop = FALSE]))

save_result(out, function(d) {
  counts <- data.frame(organ = levels(organ), n_metacells = as.integer(table(organ)))
  write_tsv(counts, file.path(d, "organ_counts.tsv"))
  write_matrix(means, file.path(d, "organ_mean.tsv"))
  write_matrix(z, file.path(d, "top_z.tsv"))
  height <- max(4, 2.3 + 0.24 * length(selected))
  width <- max(8, 4 + ncol(means) * 0.82)
  note <- sprintf("%d regulons with the largest variation across organ means", length(selected))
  save_panel(heat_panel(raw, "Mean regulon activity", note, "AUC"), d, "organ_mean", width, height)
  save_panel(heat_panel(z, "Activity relative to each regulon’s mean", note, "Z-score", TRUE),
             d, "organ_z", width, height)

  p <- ggplot(box, aes(organ, auc, fill = organ)) +
    geom_boxplot(linewidth = 0.32, outlier.size = 0.5, outlier.alpha = 0.35, width = 0.66) +
    facet_wrap(~regulon, ncol = 2, scales = "free_y") + scale_fill_manual(values = palette_for(levels(organ))) +
    labs(title = "Regulon activity within organs", subtitle = "Each metacell contributes once. Panels have separate AUC scales.",
         x = NULL, y = "AUCell score") + paper() +
    theme(legend.position = "none", axis.text.x = element_text(angle = 35, hjust = 1))
  save_panel(p, d, "organ_boxplots", 12, 1.5 + 2.5 * ceiling(length(show) / 2))
})
