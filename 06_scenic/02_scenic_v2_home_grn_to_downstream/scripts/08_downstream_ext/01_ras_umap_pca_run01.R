# 功能：在已有 metacell RAS（AUCell）上做 UMAP 与 PCA。
# 方法跟随教学课 scripts/03_ifnb_affected_cell_types.R：
#   RunUMAP(features = 全部 regulon, metric = "correlation")
#   ScaleData 后 RunPCA(features = 全部 regulon)
# 这里不用 Seurat 对象，以免 v4/v5 接口差异；改用 uwot::umap 与 prcomp，参数对齐 Seurat 默认值（见 PARAMETERS.md）。
# 不读取单细胞矩阵，不按 n_cells 加权。细胞类型着色把 unknown 单列为 Unknown。
# 零方差 regulon（数据检测，不写死名字）保留在结果表中并记账；UMAP 仍用全部列，
# PCA/scale 只排除零方差列，以免除以 0。这是数值稳定性处理，不是科学筛选。
# 运行：Rscript 本脚本的绝对路径 config.yaml的绝对路径

source_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(source_dir, "00_common_run01.R"))
require_packages(c("yaml", "ggplot2", "uwot"))

cfg <- yaml::read_yaml(commandArgs(trailingOnly = TRUE)[1])
OUT <- cfg$outputs$ras_umap_pca
stop_if_output_exists(OUT)
dat <- read_auc_and_meta(cfg)
auc <- dat$auc
meta <- dat$meta

umap_metric <- cfg$parameters$umap_metric
if (null_or_empty(umap_metric)) umap_metric <- "correlation"
umap_n_neighbors <- as.integer(cfg$parameters$umap_n_neighbors)
umap_min_dist <- as.numeric(cfg$parameters$umap_min_dist)
umap_spread <- as.numeric(cfg$parameters$umap_spread)
umap_seed <- as.integer(cfg$parameters$umap_seed)
pca_n_pcs <- as.integer(cfg$parameters$pca_n_pcs)
pca_scale_max <- as.numeric(cfg$parameters$pca_scale_max)
point_size <- as.numeric(cfg$parameters$scatter_point_size)

# UMAP 直接做在未缩放的 RAS 上（对应 Seurat 对 AUCell data slot 指定 features 的用法，不先 PCA）。
# 不用教学课后半段探索性的 n.neighbors=500、min.dist=0.05。
set.seed(umap_seed)
umap_emb <- uwot::umap(
  X = auc,
  n_neighbors = umap_n_neighbors,
  n_components = 2L,
  metric = umap_metric,
  min_dist = umap_min_dist,
  spread = umap_spread,
  learning_rate = 1,
  set_op_mix_ratio = 1,
  local_connectivity = 1,
  repulsion_strength = 1,
  negative_sample_rate = 5,
  n_epochs = NULL,
  scale = FALSE,
  ret_nn = FALSE,
  n_threads = 1,
  n_sgd_threads = 1,
  verbose = TRUE
)
colnames(umap_emb) <- c("umapRAS_1", "umapRAS_2")
rownames(umap_emb) <- rownames(auc)

# ScaleData / PCA：零方差列无法除以标准差，必须排除；UMAP 已用全部 133 列算完则保持。
zv <- zero_variance_flag(auc)
n_zero_variance <- sum(zv)
auc_pca <- auc[, !zv, drop = FALSE]
if (ncol(auc_pca) < 2) stop("非零方差 regulon 少于 2 个，无法做 PCA。")
# ScaleData 默认：对每个 regulon 跨 metacell 中心化并除以标准差，再把绝对值截断到 scale.max=10。
scaled <- scale(auc_pca, center = TRUE, scale = TRUE)
if (any(!is.finite(scaled))) stop("排除零方差列后，Scale 仍出现非有限值。")
scaled[scaled > pca_scale_max] <- pca_scale_max
scaled[scaled < -pca_scale_max] <- -pca_scale_max
max_pcs <- min(pca_n_pcs, nrow(scaled) - 1L, ncol(scaled) - 1L)
pca <- prcomp(scaled, center = FALSE, scale. = FALSE, rank. = max_pcs)
var_expl <- pca$sdev^2 / sum(pca$sdev^2)
pca_emb <- pca$x
colnames(pca_emb) <- paste0("pcaRAS_", seq_len(ncol(pca_emb)))
loadings <- pca$rotation
colnames(loadings) <- colnames(pca_emb)
# loadings 表保留全部 regulon；未进入 PCA 的行为 NA，并有 used_in_pca 标记。
loadings_full <- matrix(NA_real_, nrow = ncol(auc), ncol = ncol(loadings),
                        dimnames = list(colnames(auc), colnames(loadings)))
loadings_full[rownames(loadings), ] <- loadings

TMP <- make_tmp_dir(OUT)
zv_tab <- write_zero_variance_account(TMP, auc)
write.csv(data.frame(metacell_id = rownames(umap_emb), umap_emb, check.names = FALSE),
          file.path(TMP, "embeddings_umap.csv"), row.names = FALSE)
write.csv(data.frame(metacell_id = rownames(pca_emb), pca_emb, check.names = FALSE),
          file.path(TMP, "embeddings_pca.csv"), row.names = FALSE)
write.csv(data.frame(PC = colnames(pca_emb), stdev = pca$sdev[seq_len(max_pcs)],
                     variance_explained = var_expl[seq_len(max_pcs)],
                     cumulative = cumsum(var_expl[seq_len(max_pcs)])),
          file.path(TMP, "pca_variance.csv"), row.names = FALSE)
write.csv(data.frame(regulon = colnames(auc),
                    used_in_pca = !zv[colnames(auc)],
                    loadings_full, check.names = FALSE),
          file.path(TMP, "pca_loadings.csv"), row.names = FALSE)
write.csv(data.frame(metacell_id = rownames(meta),
                    organ = as.character(meta$organ),
                    cell_type = as.character(meta$cell_type),
                    cell_type_group = as.character(meta$cell_type_group),
                    is_unknown = meta$is_unknown,
                    replicate = as.character(meta$replicate),
                    n_cells = if ("n_cells" %in% names(meta)) meta$n_cells else NA,
                    check.names = FALSE),
          file.path(TMP, "metadata_used.csv"), row.names = FALSE)

plot_df <- data.frame(
  metacell_id = rownames(auc),
  umapRAS_1 = umap_emb[, 1], umapRAS_2 = umap_emb[, 2],
  pcaRAS_1 = pca_emb[, 1], pcaRAS_2 = pca_emb[, 2],
  organ = meta$organ,
  cell_type_group = meta$cell_type_group,
  stringsAsFactors = FALSE
)

theme_scatter <- ggplot2::theme_bw(base_size = 12) +
  ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                 plot.caption = ggplot2::element_text(hjust = 0, size = 8))

plot_by <- function(df, x, y, group, title, caption, xlab, ylab) {
  df2 <- df
  df2$x_plot <- df2[[x]]
  df2$y_plot <- df2[[y]]
  df2$g_plot <- df2[[group]]
  n_grp <- nlevels(df2$g_plot)
  ggplot2::ggplot(df2, ggplot2::aes(x = x_plot, y = y_plot, color = g_plot)) +
    ggplot2::geom_point(size = point_size, alpha = 0.85) +
    ggplot2::guides(color = ggplot2::guide_legend(override.aes = list(size = 2, alpha = 1), ncol = if (n_grp > 16) 2 else 1)) +
    ggplot2::labs(title = title, x = xlab, y = ylab, color = group, caption = caption) +
    theme_scatter
}

caption_umap <- paste0(
  "UMAP on metacell RAS; metric=", umap_metric,
  "; n_neighbors=", umap_n_neighbors,
  "; min_dist=", umap_min_dist,
  "; seed=", umap_seed,
  ". Equal weight per metacell. Unknown cell types plotted as ", dat$unknown_label, "."
)
caption_pca <- paste0(
  "PCA on scaled metacell RAS (center+scale, scale.max=", pca_scale_max,
  "; n_pcs=", max_pcs, "). Used ", ncol(auc_pca), "/", ncol(auc),
  " regulons; ", n_zero_variance,
  " zero-variance regulon(s) excluded from scale/PCA only (numerical stability, not a scientific filter)."
)

save_pdf_png(file.path(TMP, "01_umap_by_organ"), function() {
  print(plot_by(plot_df, "umapRAS_1", "umapRAS_2", "organ",
                "UMAP on RAS | colored by organ", caption_umap, "umapRAS_1", "umapRAS_2"))
}, width = 8.5, height = 6)
save_pdf_png(file.path(TMP, "02_umap_by_cell_type"), function() {
  print(plot_by(plot_df, "umapRAS_1", "umapRAS_2", "cell_type_group",
                "UMAP on RAS | colored by cell type (Unknown listed separately)",
                caption_umap, "umapRAS_1", "umapRAS_2"))
}, width = 11, height = 7)
save_pdf_png(file.path(TMP, "03_pca_by_organ"), function() {
  print(plot_by(plot_df, "pcaRAS_1", "pcaRAS_2", "organ",
                "PCA on RAS | colored by organ", caption_pca, "pcaRAS_1", "pcaRAS_2"))
}, width = 8.5, height = 6)
save_pdf_png(file.path(TMP, "04_pca_by_cell_type"), function() {
  print(plot_by(plot_df, "pcaRAS_1", "pcaRAS_2", "cell_type_group",
                "PCA on RAS | colored by cell type (Unknown listed separately)",
                caption_pca, "pcaRAS_1", "pcaRAS_2"))
}, width = 11, height = 7)

elbow <- data.frame(PC = seq_len(max_pcs), variance_explained = var_expl[seq_len(max_pcs)])
save_pdf_png(file.path(TMP, "05_pca_elbow"), function() {
  print(
    ggplot2::ggplot(elbow, ggplot2::aes(PC, variance_explained)) +
      ggplot2::geom_col(fill = "#74A9CF", width = 0.8) +
      ggplot2::labs(title = "PCA on RAS | variance explained",
                    y = "Proportion of variance",
                    caption = "Seurat ElbowPlot equivalent; no dataset-specific PC cutoff is applied.") +
      theme_scatter
  )
}, width = 7, height = 4.5)

# 前两个 PC 的 loadings，全部画出，不做“重要 regulon”筛选。
load_df <- data.frame(
  regulon = rownames(loadings),
  pcaRAS_1 = loadings[, 1],
  pcaRAS_2 = loadings[, 2],
  stringsAsFactors = FALSE
)
save_pdf_png(file.path(TMP, "06_pca_loadings_pc1_pc2"), function() {
  print(
    ggplot2::ggplot(load_df, ggplot2::aes(pcaRAS_1, pcaRAS_2, label = regulon)) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey70") +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey70") +
      ggplot2::geom_point(size = 1.4, color = "#2166AC") +
      ggplot2::labs(title = "PCA on RAS | feature loadings (PC1 vs PC2)",
                    caption = paste0("Plotted ", nrow(load_df), " regulons used in PCA; zero-variance regulons omitted from this plot only and kept as NA in pca_loadings.csv. No loading cutoff.")) +
      theme_scatter
  )
}, width = 7, height = 6)

info <- data.frame(
  run_tag = cfg$parameters$run_tag,
  n_metacells = nrow(auc),
  n_regulons = ncol(auc),
  n_zero_variance = n_zero_variance,
  n_regulons_used_in_pca = ncol(auc_pca),
  n_regulons_used_in_umap = ncol(auc),
  zero_variance_excluded_from = "pca_scale_only",
  n_unknown = dat$n_unknown,
  n_cell_type_groups = nlevels(meta$cell_type_group),
  umap_metric = umap_metric,
  umap_n_neighbors = umap_n_neighbors,
  umap_min_dist = umap_min_dist,
  umap_spread = umap_spread,
  umap_seed = umap_seed,
  pca_n_pcs_requested = pca_n_pcs,
  pca_n_pcs_computed = max_pcs,
  pca_scale_max = pca_scale_max,
  pc1_variance_explained = var_expl[1],
  pc2_variance_explained = var_expl[2],
  host = Sys.info()[["nodename"]],
  auc = cfg$inputs$auc,
  auc_md5 = unname(tools::md5sum(cfg$inputs$auc)),
  metadata = cfg$inputs$metadata,
  metadata_md5 = unname(tools::md5sum(cfg$inputs$metadata)),
  summary = if (null_or_empty(cfg$inputs$summary)) "" else cfg$inputs$summary,
  stringsAsFactors = FALSE
)
write_run_info(file.path(TMP, "run_info.txt"), info)
finalize_output_dir(TMP, OUT)
cat("完成：", OUT, "\n查看 UMAP/PCA 图、embeddings 与 pca_variance.csv。\n")
