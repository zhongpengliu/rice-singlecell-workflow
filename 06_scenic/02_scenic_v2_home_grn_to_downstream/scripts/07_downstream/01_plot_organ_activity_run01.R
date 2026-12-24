# 功能：按器官展示 metacell 的 regulon 活性（忠实移植 v1 01_plot_organ_activity.R）。
# 输入：config 中的 AUCell CSV（行=metacell，列=regulon）及 v2 metacell metadata TSV。
# 输出：器官平均 AUC、Z-score 热图、活性箱线图和用于作图的数据表。
# 每个 metacell 等权；箱线图是描述性比较，不把 metacell 当生物学重复，不按 n_cells 加权。
# 器官标签读取 metadata 的 organ 列；禁用 v1 的 METACELL_ID 正则。
# 运行：Rscript 本脚本的绝对路径 config.yaml的绝对路径

library(yaml)
library(ggplot2)
library(pheatmap)

cfg <- read_yaml(commandArgs(trailingOnly = TRUE)[1])
OUT <- cfg$outputs$activity
if (file.exists(OUT)) stop("输出目录已存在，请为新一轮作图指定新目录：", OUT)
TMP <- paste0(OUT, ".tmp")
if (file.exists(TMP)) {
  message("removing leftover tmp dir: ", TMP)
  unlink(TMP, recursive = TRUE)
}

# AUCell：首列必须是 Cell；列名全部为 LOC-Os*(+)。
auc_header <- readLines(cfg$inputs$auc, n = 1L, encoding = "UTF-8")
auc_cols <- strsplit(auc_header, ",", fixed = TRUE)[[1]]
if (!length(auc_cols) || auc_cols[[1]] != "Cell") {
  stop("AUCell 表头第一列不是 Cell：", paste(head(auc_cols, 3), collapse = ","))
}
auc <- read.csv(cfg$inputs$auc, row.names = 1, check.names = FALSE)
expected_n_metacells <- as.integer(cfg$parameters$expected_n_metacells)
expected_n_regulons <- as.integer(cfg$parameters$expected_n_regulons)
if (nrow(auc) != expected_n_metacells || ncol(auc) != expected_n_regulons) {
  stop("AUCell 形状为 ", nrow(auc), " x ", ncol(auc),
       "，期望 ", expected_n_metacells, " x ", expected_n_regulons)
}
if (!all(grepl("^LOC-Os.*\\(\\+\\)$", colnames(auc)))) {
  stop("AUCell 列名必须全部为 LOC-Os*(+)，异常例：",
       paste(head(colnames(auc)[!grepl("^LOC-Os.*\\(\\+\\)$", colnames(auc))], 5), collapse = ", "))
}

# v2 metadata 是 TSV，含 metacell_id 与现成 organ 列。
meta <- read.delim(cfg$inputs$metadata, check.names = FALSE, stringsAsFactors = FALSE)
if (!all(c("metacell_id", "organ") %in% names(meta))) {
  stop("metadata 缺少 metacell_id 或 organ 列：", paste(names(meta), collapse = ", "))
}
if (anyDuplicated(meta$metacell_id)) stop("metadata 的 metacell_id 有重复")
if (nrow(meta) != expected_n_metacells) {
  stop("metadata 行数为 ", nrow(meta), "，期望 ", expected_n_metacells)
}
rownames(meta) <- meta$metacell_id

stopifnot(!anyDuplicated(colnames(auc)), all(vapply(auc, is.numeric, logical(1))),
          setequal(rownames(auc), rownames(meta)))
auc <- as.matrix(auc)
stopifnot(all(is.finite(auc)), all(auc >= 0))
meta <- meta[rownames(auc), , drop = FALSE]

# 禁用 v1 的 sub("\\.METACELL_[0-9]+$", ...)：该正则对 v2 ID 全部不匹配。
# 直接使用 metadata 中已有的 organ 列。
organs <- unlist(cfg$parameters$organ_order)
if (!setequal(unique(as.character(meta$organ)), organs)) {
  stop("metadata 的 organ 取值必须恰好是配置中的八个器官。实际：",
       paste(sort(unique(as.character(meta$organ))), collapse = ", "))
}
organs <- organs[organs %in% meta$organ]
if (length(organs) < 2) stop("器官比较至少需要两个器官。")

# 与 07-2 汇总表核对：AUCell 的 133 个 regulon 名称应与 summary 一致。
if (!file.exists(cfg$inputs$summary) || file.info(cfg$inputs$summary)$size == 0) {
  stop("07-2 汇总表不存在或为空：", cfg$inputs$summary)
}
summary <- read.delim(cfg$inputs$summary, check.names = FALSE, stringsAsFactors = FALSE)
if (!("regulon" %in% names(summary))) stop("汇总表缺少 regulon 列")
if (!setequal(colnames(auc), summary$regulon)) {
  stop("AUCell 列名与 07-2 汇总表 regulon 列不一致")
}

# loom 仅作对照预检，不读入表达矩阵参与作图。
loom_p <- cfg$inputs$loom
expected_loom_md5 <- cfg$parameters$expected_loom_md5
loom_md5 <- NA_character_
if (!is.null(loom_p) && nzchar(loom_p)) {
  if (!file.exists(loom_p) || file.info(loom_p)$size == 0) {
    stop("对照 loom 不存在或为空：", loom_p)
  }
  loom_md5 <- unname(tools::md5sum(loom_p))
  if (!is.null(expected_loom_md5) && !identical(loom_md5, expected_loom_md5)) {
    stop("loom md5 为 ", loom_md5, "，期望 ", expected_loom_md5)
  }
}

# 同一器官内，对每个 regulon 的 metacell AUC 求平均，不按 n_cells / CELL_COUNT 加权。
mean.auc <- do.call(cbind, lapply(organs, function(organ) {
  colMeans(auc[meta$organ == organ, , drop = FALSE])
}))
colnames(mean.auc) <- organs
rownames(mean.auc) <- colnames(auc)
between.sd <- apply(mean.auc, 1, sd)
ranked <- names(sort(between.sd[between.sd > 0], decreasing = TRUE))
if (!length(ranked)) stop("所有 regulon 的器官平均值相同，没有可展示的器官间变化。")
selected <- head(ranked, cfg$parameters$heatmap_top_n)

dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)
dir.create(TMP, recursive = TRUE)
write.csv(mean.auc, file.path(TMP, "organ_mean_AUC.csv"))
write.csv(meta, file.path(TMP, "metacell_metadata_with_organ.csv"))
write.csv(data.frame(organ = organs,
                    n_metacells = as.integer(table(factor(meta$organ, levels = organs)))),
          file.path(TMP, "organ_metacell_counts.csv"), row.names = FALSE)
write.csv(data.frame(regulon = names(between.sd), between_organ_sd = between.sd,
                    selected_for_heatmap = names(between.sd) %in% selected),
          file.path(TMP, "regulon_plot_selection.csv"), row.names = FALSE)

# 选取器官平均 AUC 变化最大的 regulon；它们不是经检验的“差异 regulon”。
raw <- mean.auc[selected, , drop = FALSE]
z <- t(scale(t(raw)))
write.csv(z, file.path(TMP, "selected_regulon_row_Zscore.csv"))
height <- max(5, 2.5 + 0.20 * length(selected))
for (extension in c("pdf", "png")) {
  pheatmap(raw, cluster_rows = nrow(raw) > 1, cluster_cols = FALSE,
           color = colorRampPalette(c("#F7FBFF", "#2171B5", "#08306B"))(100),
           main = "Organ mean regulon AUC | equal weight per metacell",
           fontsize_row = 8, border_color = NA, width = 11, height = height,
           filename = file.path(TMP, paste0("01_organ_mean_AUC.", extension)))
  zlim <- max(abs(z))
  pheatmap(z, cluster_rows = nrow(z) > 1, cluster_cols = FALSE,
           color = colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(100),
           breaks = seq(-zlim, zlim, length.out = 101),
           main = "Organ activity pattern | row Z-score of organ mean AUC",
           fontsize_row = 8, border_color = NA, width = 11, height = height,
           filename = file.path(TMP, paste0("02_organ_activity_Zscore.", extension)))
}

# 箱线图保留每个 metacell 的原始 AUC，不能把 Z-score 当作 AUC。
box.regulons <- head(ranked, cfg$parameters$boxplot_top_n)
plot.data <- do.call(rbind, lapply(box.regulons, function(regulon) {
  data.frame(metacell = rownames(auc), organ = meta$organ,
             regulon = regulon, AUC = auc[, regulon])
}))
plot.data$organ <- factor(plot.data$organ, levels = organs)
plot.data$regulon <- factor(plot.data$regulon, levels = box.regulons)
write.csv(plot.data, file.path(TMP, "boxplot_AUC_data.csv"), row.names = FALSE)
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
  ggsave(file.path(TMP, paste0("03_regulon_AUC_boxplots.", extension)), p,
         width = 12, height = 3.2 * ceiling(length(box.regulons) / 2), dpi = 300)
}

info <- data.frame(
  run_tag = cfg$parameters$run_tag,
  heatmap_top_n = cfg$parameters$heatmap_top_n,
  boxplot_top_n = cfg$parameters$boxplot_top_n,
  n_metacells = nrow(auc),
  n_regulons = ncol(auc),
  n_selected_heatmap = length(selected),
  n_selected_boxplot = length(box.regulons),
  host = Sys.info()[["nodename"]],
  auc = cfg$inputs$auc,
  auc_md5 = unname(tools::md5sum(cfg$inputs$auc)),
  metadata = cfg$inputs$metadata,
  metadata_md5 = unname(tools::md5sum(cfg$inputs$metadata)),
  summary = cfg$inputs$summary,
  summary_md5 = unname(tools::md5sum(cfg$inputs$summary)),
  loom = if (is.null(loom_p)) "" else loom_p,
  loom_md5 = loom_md5,
  stringsAsFactors = FALSE
)
write.table(info, file.path(TMP, "run_info.txt"), sep = "\t", row.names = FALSE, quote = FALSE)

if (file.exists(OUT)) stop("输出目录在写入过程中已出现，拒绝覆盖：", OUT)
ok <- file.rename(TMP, OUT)
if (!isTRUE(ok)) stop("无法将临时目录改名为正式输出：", TMP, " -> ", OUT)
cat("完成：", OUT, "\n查看两种热图、箱线图及 organ_metacell_counts.csv。\n")
