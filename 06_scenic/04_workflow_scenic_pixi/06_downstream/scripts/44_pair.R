# 第 44 步。指定 TF 和基因，描述全部 metacell 及各器官内的表达相关性。
source("06_downstream/scripts/io.R")
source("06_downstream/scripts/expression_io.R")
source("06_downstream/scripts/figures.R")
args <- commandArgs(TRUE)
if (length(args) != 6L) stop("用法：44_pair.R expression.loom metacells.tsv tf_target.tsv TF target 输出目录")
tf <- args[4]
target <- args[5]
out <- args[6]
require_new(out)
if (tf == target) stop("请指定不同的两个基因。")
x <- read_expression(args[1], c(tf, target))
meta <- read_meta(args[2], rownames(x))
pairs <- read.delim(args[3], quote = "", check.names = FALSE)
hit <- pairs[pairs$TF == tf & pairs$target == target, ]
if (nrow(hit) > 1) stop("同一条边重复出现。")
weight <- if (nrow(hit)) hit$importance else NA_real_
points <- data.frame(metacell_id = rownames(x), organ = meta$organ,
                     tf_expr = x[, tf], target_expr = x[, target])
groups <- levels(meta$organ)
if ("Overall" %in% groups) stop("Overall 是汇总行的保留名称。")
summary <- do.call(rbind, lapply(c("Overall", groups), function(g) {
  y <- if (g == "Overall") points else points[points$organ == g, ]
  stat <- cor_pair(y$tf_expr, y$target_expr, 3L)
  status <- if (nrow(y) < 3) "TOO_FEW" else if (is.na(stat["pearson"])) "ZERO_VARIANCE" else "OK"
  data.frame(TF = tf, target, organ = g, in_regulon = nrow(hit) == 1, importance = weight, status, t(stat))
}))

# 即使未入选调控子也允许查询。图上注明本批次的成员身份，避免误读成结合验证。
title <- paste(tf, "and", target)
note <- if (nrow(hit)) "Member in the current regulon" else "Not a member in the current regulon"
colors <- palette_for(groups)
p <- ggplot(points, aes(tf_expr, target_expr, colour = organ)) +
  geom_point(size = 1.05, alpha = 0.5) + scale_colour_manual(values = colors) +
  labs(title = title, subtitle = note, x = paste(tf, "log1p(CP10K)"), y = paste(target, "log1p(CP10K)"),
       colour = "Organ", caption = "Each point is one metacell. Expression association alone cannot establish direct regulation.") +
  paper()
overall <- p + labs(subtitle = sprintf("%s   |   Pearson r = %.3f   |   Spearman rho = %.3f",
                                        note, summary$pearson[1], summary$spearman[1]))
labels <- setNames(sprintf("%s  |  r = %.2f", groups, summary$pearson[-1]), groups)
cols <- if (length(groups) <= 4) 2 else if (length(groups) == 8) 4 else 3
by_organ <- p + facet_wrap(vars(organ), ncol = cols, labeller = as_labeller(labels)) + theme(legend.position = "none")
save_result(out, function(d) {
  write_tsv(points, file.path(d, "points.tsv"))
  write_tsv(summary, file.path(d, "by_organ.tsv"))
  save_panel(overall, d, "overall", 9.5, 6)
  save_panel(by_organ, d, "by_organ", 2 + cols * 3.1, 2.1 + 2.7 * ceiling(length(groups) / cols))
})
cat("regulon member", nrow(hit) == 1, " overall Pearson", summary$pearson[1], "\n")
