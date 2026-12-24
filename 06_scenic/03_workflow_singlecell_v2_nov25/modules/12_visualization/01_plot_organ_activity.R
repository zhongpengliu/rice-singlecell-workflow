# 功能：按器官展示 metacell 的 regulon 活性。
# 输入：config.yaml 中的 AUCell CSV（行=metacell，列=regulon）及 metadata。
# 输出：器官平均 AUC、Z-score 热图、活性箱线图和用于作图的数据表。
# 每个 metacell 等权；箱线图是描述性比较，不把 metacell 当生物学重复。
# 运行：Rscript 本脚本的绝对路径 config.yaml的绝对路径

library(yaml)
library(ggplot2)
library(pheatmap)

config.file <- commandArgs(trailingOnly = TRUE)[1]
source(file.path(Sys.getenv("SCENIC_PROJECT_ROOT"), "modules/config_utils.R"))
cfg <- read_workflow_config(config.file)
OUT <- cfg$outputs$activity
if (file.exists(OUT)) stop("输出目录已存在，请为新一轮作图指定新目录：", OUT)

auc <- read.csv(cfg$inputs$auc, row.names = 1, check.names = FALSE)
meta <- read.csv(cfg$inputs$metadata, row.names = 1, check.names = FALSE)
stopifnot(!anyDuplicated(colnames(auc)), all(vapply(auc, is.numeric, logical(1))),
          setequal(rownames(auc), rownames(meta)))
auc <- as.matrix(auc)
stopifnot(all(is.finite(auc)), all(auc >= 0))
meta <- meta[rownames(auc), , drop = FALSE]

# 新版直接读取 organ；旧 metadata 的行名仅在明确符合旧格式时使用。
if (!"organ" %in% names(meta)) {
  suffix <- "\\.METACELL_[0-9]+$"
  if (!all(grepl(suffix, rownames(meta)))) stop("metadata 缺少 organ 且不符合旧 metacell 命名")
  meta$organ <- sub(suffix, "", rownames(meta))
  message("已按旧版 metacell ID 恢复器官")
}
organs <- unlist(cfg$parameters$organ_order)
stopifnot(all(meta$organ %in% organs))
organs <- organs[organs %in% meta$organ]
if (length(organs) < 2) stop("器官比较至少需要两个器官。")

# 同一器官内，对每个 regulon 的 metacell AUC 求平均，不按 CELL_COUNT 加权。
mean.auc <- do.call(cbind, lapply(organs, function(organ) {
  colMeans(auc[meta$organ == organ, , drop = FALSE])
}))
colnames(mean.auc) <- organs
rownames(mean.auc) <- colnames(auc)
between.sd <- apply(mean.auc, 1, sd)
ranked <- names(sort(between.sd[between.sd > 0], decreasing = TRUE))
if (!length(ranked)) stop("所有 regulon 的器官平均值相同，没有可展示的器官间变化。")
selected <- head(ranked, cfg$parameters$heatmap_top_n)

dir.create(OUT, recursive = TRUE)
write.csv(mean.auc, file.path(OUT, "organ_mean_AUC.csv"))
write.csv(meta, file.path(OUT, "metacell_metadata_with_organ.csv"))
write.csv(data.frame(organ = organs,
                    n_metacells = as.integer(table(factor(meta$organ, levels = organs)))),
          file.path(OUT, "organ_metacell_counts.csv"), row.names = FALSE)
write.csv(data.frame(regulon = names(between.sd), between_organ_sd = between.sd,
                    selected_for_heatmap = names(between.sd) %in% selected),
          file.path(OUT, "regulon_plot_selection.csv"), row.names = FALSE)

# 选取器官平均 AUC 变化最大的 regulon；它们不是经检验的“差异 regulon”。
raw <- mean.auc[selected, , drop = FALSE]
z <- t(scale(t(raw)))
write.csv(z, file.path(OUT, "selected_regulon_row_Zscore.csv"))
height <- max(5, 2.5 + 0.20 * length(selected))
for (extension in c("pdf", "png")) {
  pheatmap(raw, cluster_rows = nrow(raw) > 1, cluster_cols = FALSE,
           color = colorRampPalette(c("#F7FBFF", "#2171B5", "#08306B"))(100),
           main = "Organ mean regulon AUC | equal weight per metacell",
           fontsize_row = 8, border_color = NA, width = 11, height = height,
           filename = file.path(OUT, paste0("01_organ_mean_AUC.", extension)))
  zlim <- max(abs(z))
  pheatmap(z, cluster_rows = nrow(z) > 1, cluster_cols = FALSE,
           color = colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(100),
           breaks = seq(-zlim, zlim, length.out = 101),
           main = "Organ activity pattern | row Z-score of organ mean AUC",
           fontsize_row = 8, border_color = NA, width = 11, height = height,
           filename = file.path(OUT, paste0("02_organ_activity_Zscore.", extension)))
}

# 箱线图保留每个 metacell 的原始 AUC，不能把 Z-score 当作 AUC。
box.regulons <- head(ranked, cfg$parameters$boxplot_top_n)
plot.data <- do.call(rbind, lapply(box.regulons, function(regulon) {
  data.frame(metacell = rownames(auc), organ = meta$organ,
             regulon = regulon, AUC = auc[, regulon])
}))
plot.data$organ <- factor(plot.data$organ, levels = organs)
plot.data$regulon <- factor(plot.data$regulon, levels = box.regulons)
write.csv(plot.data, file.path(OUT, "boxplot_AUC_data.csv"), row.names = FALSE)
p <- ggplot(plot.data, aes(organ, AUC)) +
  geom_boxplot(fill = "#74A9CF", width = 0.65, outlier.size = 0.45) +
  facet_wrap(~regulon, ncol = 2, scales = "free_y") +
  labs(x = "Organ", y = "Regulon AUC per metacell",
       title = "Regulon activity distributions across organs",
       caption = "Selected by variation of organ means; descriptive comparison, without significance testing.") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.minor = element_blank(), plot.caption = element_text(hjust = 0))
for (extension in c("pdf", "png")) {
  ggsave(file.path(OUT, paste0("03_regulon_AUC_boxplots.", extension)), p,
         width = 12, height = 3.2 * ceiling(length(box.regulons) / 2), dpi = 300)
}
cat("完成：", OUT, "\n查看两种热图、箱线图及 organ_metacell_counts.csv。\n")
