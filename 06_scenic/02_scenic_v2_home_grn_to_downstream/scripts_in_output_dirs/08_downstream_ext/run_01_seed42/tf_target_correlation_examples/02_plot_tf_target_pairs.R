# Plot two motif-supported TF-target pairs on metacell expression.
# Output only to tf_target_correlation_examples/. Does not modify official 01-05 dirs.

suppressPackageStartupMessages({
  library(hdf5r)
  library(ggplot2)
})

loom_path <- "/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/03_expression/01_metacells/05_expression_for_scenic.loom"
meta_path <- "/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/03_expression/01_metacells/02_metacell_metadata.tsv"
out_dir <- "/public/home/liuzhongpeng/scenic_v2_home/08_downstream_ext/run_01_seed42/tf_target_correlation_examples"

organ_order <- c("Culm", "Flag_Leaf", "Leaf", "Root", "SAM", "Tiller_Bud", "SP", "Spikelet")
organ_cols <- c(
  Culm = "#0072B2",
  Flag_Leaf = "#009E73",
  Leaf = "#56B4E9",
  Root = "#E69F00",
  SAM = "#D55E00",
  Tiller_Bud = "#CC79A7",
  SP = "#000000",
  Spikelet = "#F0E442"
)

pairs <- data.frame(
  TF = c("LOC-Os03g60080", "LOC-Os08g38220"),
  target = c("LOC-Os07g46670", "LOC-Os06g04230"),
  regulon = c("LOC-Os03g60080(+)", "LOC-Os08g38220(+)"),
  importance = c(52.535281889638135, 33.376602178486124),
  importance_rank = c("7/20255", "11/19019"),
  stringsAsFactors = FALSE
)

f <- H5File$new(loom_path, mode = "r")
on.exit(try(f$close_all(), silent = TRUE), add = TRUE)
mat_ds <- f[["matrix"]]
genes <- f[["row_attrs"]][["Gene"]][]
cells <- f[["col_attrs"]][["CellID"]][]
stopifnot(length(cells) == mat_ds$dims[1], length(genes) == mat_ds$dims[2])
need <- unique(c(pairs$TF, pairs$target))
stopifnot(all(need %in% genes))
expr <- mat_ds[, match(need, genes), drop = FALSE]
colnames(expr) <- need
rownames(expr) <- cells

meta <- read.delim(meta_path, stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(setequal(meta$metacell_id, cells))
meta <- meta[match(cells, meta$metacell_id), , drop = FALSE]
meta$organ <- factor(as.character(meta$organ), levels = organ_order)
stopifnot(!any(is.na(meta$organ)))

fmt_p <- function(p) {
  if (!is.finite(p)) return("NA")
  if (p < 2.2e-16) return("< 2.2e-16")
  format(p, digits = 3, scientific = TRUE)
}

save_png_pdf <- function(stub, fun, width, height, dpi = 300) {
  png(paste0(stub, ".png"), width = width, height = height, units = "in", res = dpi)
  fun()
  dev.off()
  pdf(paste0(stub, ".pdf"), width = width, height = height)
  fun()
  dev.off()
}

org_rows <- list()
stat_rows <- list()

for (i in seq_len(nrow(pairs))) {
  tf <- pairs$TF[i]
  tg <- pairs$target[i]
  df <- data.frame(
    metacell_id = cells,
    tf = expr[, tf],
    target = expr[, tg],
    organ = meta$organ,
    is_unknown = meta$is_unknown_cell_type,
    stringsAsFactors = FALSE
  )
  pt <- cor.test(df$tf, df$target, method = "pearson")
  st <- cor.test(df$tf, df$target, method = "spearman", exact = FALSE)
  n_tf_pos <- sum(df$tf > 0)
  n_tg_pos <- sum(df$target > 0)
  subtitle <- sprintf(
    "Pearson r = %.3f (p %s)    Spearman rho = %.3f (p %s)    n = %d metacells",
    unname(pt$estimate), fmt_p(pt$p.value),
    unname(st$estimate), fmt_p(st$p.value),
    nrow(df)
  )
  caption <- paste0(
    "Motif-supported regulon pair in ", pairs$regulon[i],
    ". GRN importance = ", signif(pairs$importance[i], 4),
    " (rank ", pairs$importance_rank[i], " edges of this TF). ",
    "Expression from 05_expression_for_scenic.loom (pySCENIC input, already normalized). ",
    "Unknown cell types are included and colored by organ, not merged. ",
    "Detected (expr>0): TF ", n_tf_pos, "/", nrow(df), ", target ", n_tg_pos, "/", nrow(df), "."
  )

  p_sc <- ggplot(df, aes(tf, target, color = organ)) +
    geom_point(size = 0.7, alpha = 0.7, stroke = 0) +
    geom_smooth(method = "lm", se = FALSE, color = "grey25", linetype = "dashed",
                linewidth = 0.5, inherit.aes = FALSE, aes(tf, target)) +
    scale_color_manual(values = organ_cols, name = "Organ") +
    guides(color = guide_legend(override.aes = list(size = 3, alpha = 1))) +
    labs(
      title = paste0(tf, "  \u2192  ", tg),
      subtitle = subtitle,
      x = paste0(tf, "  expression"),
      y = paste0(tg, "  expression"),
      caption = caption
    ) +
    theme_bw(base_size = 13) +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10),
      plot.caption = element_text(hjust = 0, size = 8),
      panel.grid.minor = element_blank(),
      legend.position = "right"
    )

  stub <- file.path(out_dir, paste0(tf, "_vs_", tg))
  save_png_pdf(stub, function() print(p_sc), width = 8.2, height = 6.4)

  org <- do.call(rbind, lapply(levels(df$organ), function(og) {
    sub <- df[df$organ == og, , drop = FALSE]
    data.frame(
      TF = tf, target = tg, organ = og, n = nrow(sub),
      mean_tf = mean(sub$tf), mean_target = mean(sub$target),
      stringsAsFactors = FALSE
    )
  }))
  org$organ <- factor(org$organ, levels = organ_order)
  org_rows[[i]] <- org

  p_org <- ggplot(org, aes(mean_tf, mean_target, color = organ, label = organ)) +
    geom_point(size = 3.2) +
    geom_text(vjust = -0.7, size = 3.2, show.legend = FALSE) +
    scale_color_manual(values = organ_cols, guide = "none") +
    labs(
      title = paste0("Organ-mean expression: ", tf, "  \u2192  ", tg),
      x = paste0("Mean ", tf, " expression"),
      y = paste0("Mean ", tg, " expression"),
      caption = "Each point is the mean of all metacells in that organ (Unknown cells kept in their organ)."
    ) +
    theme_bw(base_size = 13) +
    theme(
      plot.title = element_text(face = "bold", size = 13),
      plot.caption = element_text(hjust = 0, size = 8),
      panel.grid.minor = element_blank()
    )
  save_png_pdf(paste0(stub, "_organ_means"), function() print(p_org), width = 6.8, height = 5.4)

  stat_rows[[i]] <- data.frame(
    TF = tf, target = tg, regulon = pairs$regulon[i],
    in_regulon_pairs = TRUE,
    grn_importance = pairs$importance[i],
    grn_importance_rank_among_tf_edges = pairs$importance_rank[i],
    n = nrow(df),
    n_tf_detected = n_tf_pos,
    n_target_detected = n_tg_pos,
    pearson = unname(pt$estimate),
    pearson_p = pt$p.value,
    spearman = unname(st$estimate),
    spearman_p = st$p.value,
    mean_tf = mean(df$tf),
    mean_target = mean(df$target),
    expression_source = loom_path,
    stringsAsFactors = FALSE
  )
}

write.table(do.call(rbind, stat_rows), file.path(out_dir, "selected_pair_stats.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(do.call(rbind, org_rows), file.path(out_dir, "selected_pair_organ_means.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
message("plots written to ", out_dir)
