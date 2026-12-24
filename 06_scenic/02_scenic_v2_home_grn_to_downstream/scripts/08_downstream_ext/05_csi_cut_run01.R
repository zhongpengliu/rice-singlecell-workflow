# 功能：在已完成的 08-4 CSI 树上按确认的 h（或 k）切模块，并写出模块分配与平均活性图。
# 不重算 CSI；从 04_csi_modules/csi_matrix.csv 重建同一棵 complete-linkage 树，
# 并与已保存的 merge heights / leaf order 核对。输出写到新目录（默认 05_csi_cut/），
# 拒绝覆盖 04_csi_modules/。零方差 regulon 不进树、不进模块，但留在 133 行分配表中。
# 不套用教学课 h=5，不用 ComplexHeatmap/dendextend/Hallmark。
# 运行：Rscript 本脚本的绝对路径 config_downstream_ext_csi_cut_run01.yaml的绝对路径

source_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(source_dir, "00_common_run01.R"))
source(file.path(source_dir, "R/csi_utils.R"))
require_packages(c("yaml", "ggplot2", "pheatmap"))

cfg <- yaml::read_yaml(commandArgs(trailingOnly = TRUE)[1])
OUT <- cfg$outputs$csi_cut
if (null_or_empty(OUT)) stop("config outputs.csi_cut 不能为空")
# 硬性保护：不得把输出指到已完成的 04 目录。
csi_in_dir <- dirname(cfg$inputs$csi_matrix)
if (normalizePath(OUT, mustWork = FALSE) == normalizePath(csi_in_dir, mustWork = FALSE)) {
  stop("csi_cut 输出目录不能与 04 CSI 输入目录相同，拒绝覆盖：", OUT)
}
stop_if_output_exists(OUT)

cut_h <- cfg$parameters$csi_cut_h
cut_k <- cfg$parameters$csi_k
if (null_or_empty(cut_h) && null_or_empty(cut_k)) {
  stop("本作业需要已确认的 csi_cut_h 或 csi_k，二者不能都为空。")
}
if (!null_or_empty(cut_h)) {
  cut_h <- as.numeric(cut_h)
  if (!is.finite(cut_h) || cut_h <= 0) stop("csi_cut_h 必须是正数。")
}
if (!null_or_empty(cut_k)) {
  cut_k <- as.integer(cut_k)
  if (is.na(cut_k) || cut_k < 2) stop("csi_k 必须是 >= 2 的整数。")
}

dat <- read_auc_and_meta(cfg)
auc <- dat$auc
meta <- dat$meta
zv <- zero_variance_flag(auc)
n_zero_variance <- sum(zv)
zv_names <- colnames(auc)[zv]

csi_full <- read.csv(cfg$inputs$csi_matrix, row.names = 1, check.names = FALSE)
csi_full <- as.matrix(csi_full)
if (!setequal(rownames(csi_full), colnames(auc)) || !identical(rownames(csi_full), colnames(csi_full))) {
  stop("CSI 矩阵的行列名必须与 AUCell 的 133 个 regulon 一致。")
}
keep <- !zv
if (!identical(sort(colnames(auc)[keep]), sort(rownames(csi_full)[is.finite(diag(csi_full))]))) {
  stop("CSI 矩阵的有限对角元集合与数据检出的非零方差 regulon 不一致。")
}
csi_use <- csi_full[colnames(auc)[keep], colnames(auc)[keep], drop = FALSE]
if (any(!is.finite(csi_use))) stop("非零方差 CSI 子块仍含非有限值。")
if (nrow(csi_use) < 3) stop("非零方差 regulon 过少，无法切树。")

tree <- cluster_csi(csi_use)

mh_saved <- read.delim(cfg$inputs$hclust_merge_heights, stringsAsFactors = FALSE)
if (nrow(mh_saved) != length(tree$height)) {
  stop("重建树的合并步数 (", length(tree$height), ") 与保存的 merge heights (", nrow(mh_saved), ") 不一致。")
}
max_h_diff <- max(abs(tree$height - as.numeric(mh_saved$height)))
if (max_h_diff > 1e-8) {
  stop("重建树的合并高度与 04 保存值不一致，max abs diff=", max_h_diff)
}
leaf_saved <- readLines(cfg$inputs$hclust_leaf_order)
leaf_now <- tree$labels[tree$order]
if (!identical(leaf_now, leaf_saved)) {
  stop("重建树的叶序与 04 保存的 hclust_leaf_order.txt 不一致。")
}

cl_h <- if (!null_or_empty(cut_h)) stats::cutree(tree, h = cut_h) else NULL
cl_k <- if (!null_or_empty(cut_k)) stats::cutree(tree, k = cut_k) else NULL
if (!is.null(cl_h) && !is.null(cl_k)) {
  if (!identical(as.integer(cl_h), as.integer(cl_k))) {
    stop("csi_cut_h=", cut_h, " 与 csi_k=", cut_k, " 得到的划分不一致，请只保留其中一个或改切值。")
  }
}
cl <- if (!is.null(cl_k)) cl_k else cl_h
k_used <- length(unique(cl))
if (!is.null(cut_k) && k_used != cut_k) {
  stop("cutree 得到 ", k_used, " 个模块，与配置的 csi_k=", cut_k, " 不符。")
}

# cutree 编号按原标签出现顺序；模块名 M1..Mk。
module_levels <- sort(unique(as.integer(cl)))
module_label_of <- function(m) paste0("M", m)

assign_tab <- data.frame(
  regulon = colnames(auc),
  zero_variance = zv,
  used_in_tree = !zv,
  module = NA_integer_,
  module_label = NA_character_,
  leaf_order = NA_integer_,
  stringsAsFactors = FALSE
)
assign_tab$module[match(names(cl), assign_tab$regulon)] <- as.integer(cl)
assign_tab$module_label[match(names(cl), assign_tab$regulon)] <- module_label_of(as.integer(cl))
leaf_rank <- match(assign_tab$regulon, leaf_now)
assign_tab$leaf_order <- leaf_rank

size_tab <- as.data.frame(table(factor(cl, levels = module_levels)), stringsAsFactors = FALSE)
names(size_tab) <- c("module", "n_regulons")
size_tab$module <- as.integer(as.character(size_tab$module))
size_tab$module_label <- module_label_of(size_tab$module)
size_tab <- size_tab[order(size_tab$module), c("module", "module_label", "n_regulons")]

# 每个 metacell 的模块平均 RAS（只对模块内非零方差 regulon 取行均值）。
mod_mat <- matrix(NA_real_, nrow = nrow(auc), ncol = k_used,
                  dimnames = list(rownames(auc), module_label_of(module_levels)))
for (m in module_levels) {
  regs <- names(cl)[cl == m]
  mod_mat[, module_label_of(m)] <- rowMeans(auc[, regs, drop = FALSE])
}

# 器官 / 细胞类型的模块平均活性（组内再对 metacell 取均值），仅作描述。
organ_mean <- do.call(rbind, lapply(levels(meta$organ), function(og) {
  idx <- meta$organ == og
  colMeans(mod_mat[idx, , drop = FALSE])
}))
rownames(organ_mean) <- levels(meta$organ)
ct_levels <- levels(meta$cell_type_group)
ct_mean <- do.call(rbind, lapply(ct_levels, function(ct) {
  idx <- meta$cell_type_group == ct
  colMeans(mod_mat[idx, , drop = FALSE])
}))
rownames(ct_mean) <- ct_levels

TMP <- make_tmp_dir(OUT)
zv_tab <- write_zero_variance_account(TMP, auc)
write.table(assign_tab, file.path(TMP, "module_assignment.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(size_tab, file.path(TMP, "module_sizes.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.csv(data.frame(metacell_id = rownames(mod_mat), mod_mat, check.names = FALSE),
          file.path(TMP, "module_mean_ras.csv"), row.names = FALSE)
write.csv(data.frame(organ = rownames(organ_mean), organ_mean, check.names = FALSE),
          file.path(TMP, "module_mean_by_organ.csv"), row.names = FALSE)
write.csv(data.frame(cell_type_group = rownames(ct_mean), ct_mean, check.names = FALSE),
          file.path(TMP, "module_mean_by_cell_type.csv"), row.names = FALSE)

h_for_plot <- if (!null_or_empty(cut_h)) cut_h else {
  n_leaf <- length(tree$labels)
  # k 个簇：最后完成的合并高度与下一合并高度之间；画线取间隙中点。
  lo <- tree$height[n_leaf - k_used]
  hi <- tree$height[n_leaf - k_used + 1L]
  (lo + hi) / 2
}
cut_caption <- paste0(
  "Cut on the existing 04 tree (complete linkage, dist of rows of 1-CSI). ",
  "h=", if (!null_or_empty(cut_h)) cut_h else "NA",
  ", k=", k_used, ". Sizes: ", paste(size_tab$n_regulons, collapse = ","),
  ". Zero-variance regulons excluded from the tree and modules (n=", n_zero_variance, "). ",
  "Do not use tutorial h=5."
)

save_pdf_png(file.path(TMP, "01_csi_dendrogram_cut"), function() {
  plot(tree, main = paste0("CSI hclust cut (h=",
                           if (!null_or_empty(cut_h)) cut_h else paste0("by k=", k_used),
                           ", k=", k_used, ")"),
       xlab = "", sub = cut_caption, cex = 0.55)
  stats::rect.hclust(tree, k = k_used, border = "#C0392B")
  abline(h = h_for_plot, col = "#C0392B", lty = 2, lwd = 1.5)
}, width = 14, height = 6)

# 热图：131 子集，行注释为模块。颜色仍用 CSI 数学范围 [0,1]。
ann_row <- data.frame(module = factor(module_label_of(cl[rownames(csi_use)]),
                                      levels = module_label_of(module_levels)),
                      row.names = rownames(csi_use))
mod_cols <- setNames(c("#4C78A8", "#F58518", "#54A24B", "#E45756",
                       "#B279A2", "#72B7B2", "#FF9DA6", "#9D755D", "#BAB0AC")[seq_len(k_used)],
                     module_label_of(module_levels))
for (ext in c("pdf", "png")) {
  pheatmap::pheatmap(
    csi_use,
    cluster_rows = tree,
    cluster_cols = tree,
    annotation_row = ann_row,
    annotation_col = ann_row,
    annotation_colors = list(module = mod_cols),
    color = colorRampPalette(c("#FCF8DE", "#253177"))(100),
    breaks = seq(0, 1, length.out = 101),
    main = paste0("CSI modules | h=",
                  if (!null_or_empty(cut_h)) cut_h else "NA",
                  " k=", k_used, " | ", ncol(csi_use), "/", ncol(auc), " regulons"),
    show_rownames = FALSE, show_colnames = FALSE,
    border_color = NA, fontsize = 10,
    width = 8, height = 8,
    filename = file.path(TMP, paste0("02_csi_heatmap_modules.", ext))
  )
}

# 器官 / 细胞类型模块平均活性热图（描述性，组序固定，模块按 M1..Mk）。
# 与 04 一样直接把 pdf/png 交给 pheatmap，避免 filename=NA 与自管设备冲突。
for (ext in c("pdf", "png")) {
  pheatmap::pheatmap(
    organ_mean,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    color = colorRampPalette(c("#F7FBFF", "#08306B"))(100),
    main = "Module mean RAS by organ",
    border_color = NA, fontsize = 11,
    width = 6, height = 5,
    filename = file.path(TMP, paste0("03_module_mean_by_organ.", ext))
  )
}
for (ext in c("pdf", "png")) {
  pheatmap::pheatmap(
    ct_mean,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    color = colorRampPalette(c("#F7FBFF", "#08306B"))(100),
    main = "Module mean RAS by cell type (Unknown listed last)",
    border_color = NA, fontsize = 9,
    width = 6.5, height = 8,
    filename = file.path(TMP, paste0("04_module_mean_by_cell_type.", ext))
  )
}

# 模块平均活性画在已有 08-1 UMAP 上（只读 embeddings，不重算 UMAP）。
# 不按教学课做 0.99/0.1 分位截断，也不按 CTRL/STIM 分面（水稻没有处理组）。
emb_path <- cfg$inputs$embeddings_umap
if (!null_or_empty(emb_path) && file.exists(emb_path)) {
  emb <- read.csv(emb_path, row.names = 1, check.names = FALSE)
  if (!setequal(rownames(emb), rownames(auc))) {
    stop("UMAP embeddings 的 metacell 集合与 AUCell 不一致。")
  }
  emb <- emb[rownames(auc), , drop = FALSE]
  umap_cols <- grep("^umapRAS_", names(emb), value = TRUE)
  if (length(umap_cols) < 2) stop("embeddings_umap.csv 缺少 umapRAS_1 / umapRAS_2")
  point_size <- as.numeric(cfg$parameters$scatter_point_size)
  if (is.na(point_size)) point_size <- 0.5
  plot_df <- data.frame(
    umap_1 = emb[[umap_cols[1]]],
    umap_2 = emb[[umap_cols[2]]],
    organ = meta$organ,
    stringsAsFactors = FALSE
  )
  plot_df <- cbind(plot_df, as.data.frame(mod_mat, check.names = FALSE))
  plot_one_module_umap <- function(lab) {
    # 立即绑定 lab，避免循环闭包全部落到最后一个模块。
    score <- plot_df[[lab]]
    df_one <- data.frame(umap_1 = plot_df$umap_1, umap_2 = plot_df$umap_2, score = score)
    title_lab <- lab
    save_pdf_png(file.path(TMP, paste0("05_umap_module_mean_", lab)), function() {
      print(
        ggplot2::ggplot(df_one, ggplot2::aes(umap_1, umap_2, color = score)) +
          ggplot2::geom_point(size = point_size, alpha = 0.85) +
          ggplot2::scale_color_gradientn(colors = c("#08306B", "#6BAED6", "#FDD49E", "#E31A1C"),
                                         name = title_lab) +
          ggplot2::labs(
            title = paste0("Module mean RAS on existing RAS-UMAP: ", title_lab),
            x = "umapRAS_1", y = "umapRAS_2",
            caption = "Embeddings from 01_ras_umap_pca (read-only). No display clipping. Not faceted by treatment."
          ) +
          ggplot2::theme_bw(base_size = 13) +
          ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                         plot.caption = ggplot2::element_text(hjust = 0, size = 8))
      )
    }, width = 6.5, height = 5.5)
  }
  for (lab in module_label_of(module_levels)) {
    plot_one_module_umap(lab)
  }
} else {
  warning("未找到 08-1 UMAP embeddings，跳过模块平均活性 UMAP 图。")
}

just <- c(
  "CSI module cut justification (rice run_01_seed42, 131 non-zero-variance regulons).",
  paste0("Reconstructed the 04 tree with hclust(dist(1-CSI), method='complete'); max height abs diff vs saved = ",
         format(max_h_diff, scientific = TRUE), "."),
  "Largest merge-height jump: step 127 h=5.444139 -> step 128 h=6.674022 (gap=1.2299).",
  "Recommended cut: h=6, which lies in that gap and is identical to k=4.",
  "Module sizes (cutree IDs): M2=49, M1=37, M3=26, M4=19 (min 19, max 49; no singletons).",
  "Tutorial h=5 is not used: on this tree it equals k=9 and falls in a smaller gap",
  "  (step 122 h=4.916967 -> step 123 h=5.213103, gap=0.296), comparable to early-tree gaps.",
  "Height is Euclidean distance of rows of (1-CSI) and depends on n=131; the numeric value is not transferable.",
  "Alternatives: k=5 (sizes 37,34,26,19,15; gap only 0.112); k=3 (68,37,26; gap 0.227); k=2 (68,63; gap 0.564).",
  paste0("Applied: csi_cut_h=", if (!null_or_empty(cut_h)) cut_h else "null",
         " csi_k=", if (!null_or_empty(cut_k)) cut_k else "null",
         " resulting k=", k_used, "."),
  paste0("Zero-variance regulons excluded from tree and modules: ",
         paste(zv_names, collapse = ", "), " (n=", n_zero_variance, ")."),
  "No overwrite of 04_csi_modules. No Hallmark/JASPAR enrichment."
)
writeLines(just, file.path(TMP, "CUT_JUSTIFICATION.txt"))

info <- data.frame(
  run_tag = cfg$parameters$run_tag,
  n_metacells = nrow(auc),
  n_regulons = ncol(auc),
  n_zero_variance = n_zero_variance,
  n_regulons_in_tree = ncol(csi_use),
  zero_variance_excluded_from = "tree_and_modules",
  csi_cut_h = if (!null_or_empty(cut_h)) cut_h else "null",
  csi_k_requested = if (!null_or_empty(cut_k)) cut_k else "null",
  csi_k = k_used,
  module_sizes = paste(size_tab$n_regulons, collapse = ","),
  tree_height_check_max_abs_diff = max_h_diff,
  hclust_method = "complete",
  hclust_dist = "euclidean on rows of (1 - CSI)",
  source_csi_matrix = cfg$inputs$csi_matrix,
  source_umap = if (null_or_empty(emb_path)) "NA" else emb_path,
  host = Sys.info()[["nodename"]],
  auc = cfg$inputs$auc,
  auc_md5 = unname(tools::md5sum(cfg$inputs$auc)),
  metadata = cfg$inputs$metadata,
  metadata_md5 = unname(tools::md5sum(cfg$inputs$metadata)),
  stringsAsFactors = FALSE
)
write_run_info(file.path(TMP, "run_info.txt"), info)
finalize_output_dir(TMP, OUT)
cat("完成：", OUT, "\n切树 h=", if (!null_or_empty(cut_h)) cut_h else "NA",
    " k=", k_used, " 模块大小：", paste(size_tab$n_regulons, collapse = ","), "\n", sep = "")
