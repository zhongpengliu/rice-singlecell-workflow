# 功能：计算器官和细胞类型的 Regulon Specificity Score（RSS）。
# 方法跟随教学课 scripts/09_cell_type_specific_regulons.R 与 R/regulon_specificity.R：
#   RSS = 1 - JSD(RAS, 组别指示向量)，unit="log2"，est.prob="empirical"。
# 器官 RSS：全部 3520 个 metacell。
# 细胞类型 RSS：is_unknown_cell_type 为真的 57 个 metacell 单列为 Unknown，不并入其它类型，不丢弃。
# 不按 n_cells 加权。rank 图 topn 用参照函数默认值 5，只用于标注，不是显著性筛选。
# 零方差 regulon 保留在完整 RSS 矩阵中（可能为 NA）；作图与热图只排除无有限 RSS 的行。
# 不改变 JSD 公式。失败残留的 03_rss.tmp 由 make_tmp_dir 清理，不碰已完成的 08-2。
# 运行：Rscript 本脚本的绝对路径 config.yaml的绝对路径

source_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(source_dir, "00_common_run01.R"))
source(file.path(source_dir, "R/regulon_specificity.R"))
require_packages(c("yaml", "ggplot2", "ggrepel", "philentropy", "pheatmap"))

cfg <- yaml::read_yaml(commandArgs(trailingOnly = TRUE)[1])
OUT <- cfg$outputs$rss
stop_if_output_exists(OUT)
dat <- read_auc_and_meta(cfg)
auc <- dat$auc
meta <- dat$meta

# rasMat：行=metacell，列=regulon。CSV 已是该方向，不要再转置。
rasMat <- auc
cores <- as.integer(cfg$parameters$rss_cores)
if (is.na(cores) || cores < 1) cores <- 1
topn <- as.integer(cfg$parameters$rss_rank_topn)
if (is.na(topn) || topn < 1) topn <- 5

organ_vec <- meta$organ
names(organ_vec) <- rownames(meta)
ct_vec <- meta$cell_type_group
names(ct_vec) <- rownames(meta)

organ_ind <- calIndMat(organ_vec)
ct_ind <- calIndMat(ct_vec)
# 任何一组指示列全 0 都说明水平丢失，不能继续。
if (any(colSums(organ_ind) == 0)) stop("器官指示矩阵存在空组。")
if (any(colSums(ct_ind) == 0)) stop("细胞类型指示矩阵存在空组。")
if (sum(ct_ind[, dat$unknown_label]) != dat$n_unknown) {
  stop("Unknown 指示列之和与 is_unknown_cell_type 计数不一致。")
}

message("computing organ RSS ...")
rss_organ <- calRSSMat(rasMat, organ_ind, cores = cores)
message("computing cell-type RSS ...")
rss_ct <- calRSSMat(rasMat, ct_ind, cores = cores)

TMP <- make_tmp_dir(OUT)
zv_tab <- write_zero_variance_account(TMP, auc)
write.csv(data.frame(regulon = rownames(rss_organ), rss_organ, check.names = FALSE),
          file.path(TMP, "rss_organ.csv"), row.names = FALSE)
write.csv(data.frame(regulon = rownames(rss_ct), rss_ct, check.names = FALSE),
          file.path(TMP, "rss_cell_type.csv"), row.names = FALSE)

# 长表保留全部 regulon；无有限 RSS 者 rank 为 NA，不被 sort() 丢掉。
rank_long <- function(rssMat, grouping) {
  do.call(rbind, lapply(colnames(rssMat), function(g) {
    v <- rssMat[, g]
    ord <- order(v, decreasing = TRUE, na.last = TRUE)
    v2 <- v[ord]
    finite <- is.finite(v2)
    rk <- rep(NA_integer_, length(v2))
    rk[finite] <- seq_len(sum(finite))
    data.frame(
      grouping = grouping,
      group = g,
      rank = rk,
      regulon = names(v2),
      RSS = as.numeric(v2),
      rss_finite = finite,
      stringsAsFactors = FALSE
    )
  }))
}
write.table(rbind(rank_long(rss_organ, "organ"), rank_long(rss_ct, "cell_type")),
            file.path(TMP, "rss_ranks_long.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

organ_counts <- data.frame(
  organ = colnames(organ_ind),
  n_metacells = as.integer(colSums(organ_ind)),
  stringsAsFactors = FALSE
)
ct_counts <- data.frame(
  cell_type_group = colnames(ct_ind),
  n_metacells = as.integer(colSums(ct_ind)),
  is_unknown_group = colnames(ct_ind) == dat$unknown_label,
  stringsAsFactors = FALSE
)
write.table(organ_counts, file.path(TMP, "group_counts_organ.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(ct_counts, file.path(TMP, "group_counts_cell_type.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

# 记账：未知组必须出现，且 57 个全部在列中。
unk_row <- subset(ct_counts, is_unknown_group)
if (nrow(unk_row) != 1 || unk_row$n_metacells[1] != dat$n_unknown) {
  stop("细胞类型计数表未能正确记录 Unknown 组。")
}

write_rank_plots <- function(rssMat, groups, file_stub, png_subdir) {
  plots <- lapply(groups, function(g) PlotRegulonRank(rssMat, g, topn = topn))
  grDevices::pdf(paste0(file_stub, ".pdf"), width = 6.5, height = 5)
  for (p in plots) print(p)
  grDevices::dev.off()
  png_dir <- file.path(TMP, png_subdir)
  dir.create(png_dir, recursive = TRUE, showWarnings = FALSE)
  for (i in seq_along(groups)) {
    fn <- file.path(png_dir, paste0(sprintf("%02d", i), "_", gsub("[^A-Za-z0-9_]+", "_", groups[[i]]), ".png"))
    ggplot2::ggsave(fn, plots[[i]], width = 6.5, height = 5, dpi = 300)
  }
}

write_rank_plots(rss_organ, colnames(rss_organ),
                 file.path(TMP, "01_rss_rank_organ"), "01_rss_rank_organ_png")
write_rank_plots(rss_ct, colnames(rss_ct),
                 file.path(TMP, "02_rss_rank_cell_type"), "02_rss_rank_cell_type_png")

# 描述性热图：完整 RSS 矩阵，不做阈值筛选。颜色按数据全距，不套用教学课色标切值。
heat_fun <- function(mat, main, filename_stub) {
  keep <- rowSums(is.finite(mat)) == ncol(mat)
  mat_plot <- mat[keep, , drop = FALSE]
  main <- paste0(main, " | plotted ", nrow(mat_plot), "/", nrow(mat),
                 " regulons with finite RSS (zero-variance rows kept in csv)")
  for (ext in c("pdf", "png")) {
    pheatmap::pheatmap(
      mat_plot, cluster_rows = TRUE, cluster_cols = FALSE,
      color = colorRampPalette(c("#F7FBFF", "#2171B5", "#08306B"))(100),
      main = main, fontsize_row = 7, fontsize_col = 8, border_color = NA,
      width = max(8, 0.45 * ncol(mat) + 4),
      height = max(8, 0.12 * nrow(mat) + 2),
      filename = paste0(filename_stub, ".", ext)
    )
  }
}
heat_fun(rss_organ, "RSS by organ | all 3520 metacells", file.path(TMP, "03_rss_heatmap_organ"))
heat_fun(rss_ct, "RSS by cell type | Unknown listed separately", file.path(TMP, "04_rss_heatmap_cell_type"))

info <- data.frame(
  run_tag = cfg$parameters$run_tag,
  n_metacells = nrow(auc),
  n_regulons = ncol(auc),
  n_zero_variance = sum(zv_tab$zero_variance),
  n_regulons_plotted = sum(!zv_tab$zero_variance),
  zero_variance_excluded_from = "rss_plots_and_heatmaps_only",
  n_unknown = dat$n_unknown,
  unknown_label = dat$unknown_label,
  n_organ_groups = ncol(rss_organ),
  n_cell_type_groups = ncol(rss_ct),
  unknown_column_sum = as.integer(sum(ct_ind[, dat$unknown_label])),
  rss_rank_topn = topn,
  rss_cores = cores,
  jsd_unit = "log2",
  jsd_est_prob = "empirical",
  host = Sys.info()[["nodename"]],
  auc = cfg$inputs$auc,
  auc_md5 = unname(tools::md5sum(cfg$inputs$auc)),
  metadata = cfg$inputs$metadata,
  metadata_md5 = unname(tools::md5sum(cfg$inputs$metadata)),
  stringsAsFactors = FALSE
)
write_run_info(file.path(TMP, "run_info.txt"), info)
finalize_output_dir(TMP, OUT)
cat("完成：", OUT, "\nUnknown 组记账：", dat$n_unknown, "个。\n")
