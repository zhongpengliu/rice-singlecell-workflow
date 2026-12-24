# 功能：按 regulon 活性相似性计算 CSI 矩阵，并做 complete-linkage 层次聚类。
# 方法跟随教学课 scripts/05_tf_modules.R 方法 2 与 R/tf_module_utils.R。
# 零方差 regulon 保留在完整 PCC/CSI 表中（对应行列为 NA）；Pearson、CSI 与聚类/热图只在非零方差子集上计算。
# 本轮不切树、不分配模块、不画模块平均活性。教学课的 h=5 是该人类数据上“找一个合适的 h”，
# 不是方法默认值，禁止照抄。config 中 csi_cut_h / csi_k 必须保持为空。
# 运行：Rscript 本脚本的绝对路径 config.yaml的绝对路径

source_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(source_dir, "00_common_run01.R"))
source(file.path(source_dir, "R/csi_utils.R"))
require_packages(c("yaml", "ggplot2", "pheatmap"))

cfg <- yaml::read_yaml(commandArgs(trailingOnly = TRUE)[1])
OUT <- cfg$outputs$csi_modules
stop_if_output_exists(OUT)
dat <- read_auc_and_meta(cfg)
auc <- dat$auc

cut_h <- cfg$parameters$csi_cut_h
cut_k <- cfg$parameters$csi_k
if (!null_or_empty(cut_h) || !null_or_empty(cut_k)) {
  stop("本轮不切树。请把 parameters.csi_cut_h 与 csi_k 留空（null）。",
       "切值要等看到 dendrogram 与 merge heights 后再确认，不能套用教学课的 h=5。")
}

cores <- as.integer(cfg$parameters$csi_cores)
if (is.na(cores) || cores < 1) cores <- 1

# 参照：rasMat 转为 cells x regulons 后 cor() 对列计算 Pearson 相关。
# 零方差列会使 cor() 产生非有限值，只在非零方差子集上计算；完整方阵再嵌回全部 regulon。
zv <- zero_variance_flag(auc)
n_zero_variance <- sum(zv)
auc_cor <- auc[, !zv, drop = FALSE]
if (ncol(auc_cor) < 3) stop("非零方差 regulon 过少，无法计算 CSI。")
pcc_use <- stats::cor(auc_cor)
if (any(!is.finite(pcc_use))) stop("排除零方差列后，Pearson 相关矩阵仍含非有限值。")
message("computing CSI matrix for ", ncol(auc_cor), "/", ncol(auc), " regulons ...")
csi_use <- calc_csi_matrix(pcc_use, cores = cores)
if (any(!is.finite(csi_use))) stop("CSI 矩阵含非有限值。")
if (any(csi_use < -1e-8 | csi_use > 1 + 1e-8)) {
  stop("CSI 超出 [0, 1] 数值范围，请检查实现。")
}
tree <- cluster_csi(csi_use)
pccMat <- expand_square_with_na(pcc_use, colnames(auc))
csiMat <- expand_square_with_na(csi_use, colnames(auc))

# 供后续选 h 的诊断：每一步合并高度，不作切树决定。
merge_h <- data.frame(
  merge_step = seq_along(tree$height),
  height = tree$height,
  stringsAsFactors = FALSE
)
height_summary <- data.frame(
  statistic = c("min", "q25", "median", "q75", "max"),
  height = as.numeric(quantile(tree$height, probs = c(0, 0.25, 0.5, 0.75, 1))),
  stringsAsFactors = FALSE
)

TMP <- make_tmp_dir(OUT)
zv_tab <- write_zero_variance_account(TMP, auc)
write.csv(data.frame(regulon = rownames(pccMat), pccMat, check.names = FALSE),
          file.path(TMP, "pcc_matrix.csv"), row.names = FALSE)
write.csv(data.frame(regulon = rownames(csiMat), csiMat, check.names = FALSE),
          file.path(TMP, "csi_matrix.csv"), row.names = FALSE)
write.table(merge_h, file.path(TMP, "hclust_merge_heights.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(height_summary, file.path(TMP, "hclust_height_summary.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
utils::write.table(tree$labels[tree$order], file.path(TMP, "hclust_leaf_order.txt"),
                   row.names = FALSE, col.names = FALSE, quote = FALSE)

save_pdf_png(file.path(TMP, "01_csi_dendrogram"), function() {
  plot(tree, main = "CSI hclust (complete linkage on dist(1 - CSI))",
       xlab = "", sub = paste0("No cut applied. Do not use tutorial h=5. Tree uses ",
                               ncol(auc_cor), "/", ncol(auc), " non-zero-variance regulons."),
       cex = 0.55)
}, width = 14, height = 6)

save_pdf_png(file.path(TMP, "02_csi_merge_heights"), function() {
  print(
    ggplot2::ggplot(merge_h, ggplot2::aes(merge_step, height)) +
      ggplot2::geom_line(color = "#2166AC") +
      ggplot2::geom_point(size = 0.8, color = "#2166AC") +
      ggplot2::labs(
        title = "CSI dendrogram merge heights",
        x = "Merge step (from hclust$height)",
        y = "Height",
        caption = "Diagnostic only. A cut height or k is not chosen in this run."
      ) +
      ggplot2::theme_bw(base_size = 13) +
      ggplot2::theme(plot.caption = ggplot2::element_text(hjust = 0, size = 8))
  )
}, width = 7.5, height = 5)

# 热图颜色用 CSI 的数学范围 [0, 1]，不用教学课为那份数据选的 c(0.7, 1)。
for (ext in c("pdf", "png")) {
  pheatmap::pheatmap(
    csi_use,
    cluster_rows = tree,
    cluster_cols = tree,
    color = colorRampPalette(c("#FCF8DE", "#253177"))(100),
    breaks = seq(0, 1, length.out = 101),
    main = paste0("CSI (activity similarity) | clustered, no module cut | ",
                  ncol(auc_cor), "/", ncol(auc), " regulons"),
    show_rownames = FALSE, show_colnames = FALSE,
    border_color = NA, fontsize = 10,
    width = 8, height = 8,
    filename = file.path(TMP, paste0("03_csi_heatmap.", ext))
  )
}

note <- paste(
  "CSI module cutting was intentionally skipped in this run.",
  "The tutorial cut height h=5 was chosen for the IFNB-PBMC dataset after inspecting that tree;",
  "it is not a method default and must not be reused here.",
  "Inspect 01_csi_dendrogram, 02_csi_merge_heights, and hclust_merge_heights.tsv / hclust_height_summary.tsv,",
  "then confirm a rice-specific csi_cut_h or csi_k and rerun into a new output directory.",
  "No module assignment or module-mean activity plots were written.",
  sep = "\n"
)
writeLines(note, file.path(TMP, "NOTE_cut_pending.txt"))

info <- data.frame(
  run_tag = cfg$parameters$run_tag,
  n_metacells = nrow(auc),
  n_regulons = ncol(auc),
  n_zero_variance = n_zero_variance,
  n_regulons_used_in_csi = ncol(auc_cor),
  zero_variance_excluded_from = "pearson_csi_tree_heatmap_only",
  cor_method = "pearson",
  hclust_method = "complete",
  hclust_dist = "euclidean on rows of (1 - CSI)",
  csi_cut_h = "null (not applied)",
  csi_k = "null (not applied)",
  csi_min = min(csi_use),
  csi_max = max(csi_use),
  height_min = min(tree$height),
  height_max = max(tree$height),
  csi_cores = cores,
  host = Sys.info()[["nodename"]],
  auc = cfg$inputs$auc,
  auc_md5 = unname(tools::md5sum(cfg$inputs$auc)),
  metadata = cfg$inputs$metadata,
  metadata_md5 = unname(tools::md5sum(cfg$inputs$metadata)),
  stringsAsFactors = FALSE
)
write_run_info(file.path(TMP, "run_info.txt"), info)
finalize_output_dir(TMP, OUT)
cat("完成：", OUT, "\n未切树。请先看 dendrogram 与 merge heights。\n")
