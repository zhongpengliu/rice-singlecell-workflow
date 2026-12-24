#!/usr/bin/env Rscript
# Query one transcription factor and one gene, and report expression correlation
# within each organ (and overall) on the seed-42 metacell expression loom.
#
# Usage:
#   Rscript tf_target_organ_cor.R <TF> <gene>
#
# Example:
#   Rscript tf_target_organ_cor.R LOC-Os03g60080 LOC-Os07g46670
#
# Reads only. Writes a new folder under:
#   /public/home/liuzhongpeng/scenic_v2_home/08_downstream_ext/run_01_seed42/tf_target_by_organ/

suppressPackageStartupMessages({
  library(hdf5r)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  cat("Usage: Rscript tf_target_organ_cor.R <TF> <gene>\n")
  cat("Example: Rscript tf_target_organ_cor.R LOC-Os03g60080 LOC-Os07g46670\n")
  quit(status = 2)
}
tf <- args[[1]]
tg <- args[[2]]

loom_path <- "/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/03_expression/01_metacells/05_expression_for_scenic.loom"
meta_path <- "/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/03_expression/01_metacells/02_metacell_metadata.tsv"
pairs_path <- "/public/home/liuzhongpeng/scenic_v2_home/07_downstream/02_summary/run_01_seed42/04_regulon_TF_target_pairs.tsv"
out_root <- "/public/home/liuzhongpeng/scenic_v2_home/08_downstream_ext/run_01_seed42/tf_target_by_organ"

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

safe_name <- function(x) gsub("[^A-Za-z0-9._-]+", "_", x)
pair_dir <- file.path(out_root, paste0(safe_name(tf), "_vs_", safe_name(tg)))
if (dir.exists(pair_dir)) {
  stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
  pair_dir <- paste0(pair_dir, "_", stamp)
}
dir.create(pair_dir, recursive = TRUE, showWarnings = FALSE)

f <- H5File$new(loom_path, mode = "r")
on.exit(try(f$close_all(), silent = TRUE), add = TRUE)
mat_ds <- f[["matrix"]]
genes <- f[["row_attrs"]][["Gene"]][]
cells <- f[["col_attrs"]][["CellID"]][]
if (!(length(cells) == mat_ds$dims[1] && length(genes) == mat_ds$dims[2])) {
  stop("Unexpected loom orientation: matrix ", paste(mat_ds$dims, collapse = "x"),
       " CellID=", length(cells), " Gene=", length(genes))
}

need <- c(tf, tg)
missing <- need[!need %in% genes]
if (length(missing) > 0L) {
  stop("Not in expression matrix: ", paste(unique(missing), collapse = ", "))
}

idx <- match(need, genes)
expr <- mat_ds[, idx, drop = FALSE]
colnames(expr) <- need
rownames(expr) <- cells

meta <- read.delim(meta_path, stringsAsFactors = FALSE, check.names = FALSE)
if (!setequal(meta$metacell_id, cells)) {
  stop("loom CellID set does not match metadata metacell_id")
}
meta <- meta[match(cells, meta$metacell_id), , drop = FALSE]
meta$organ <- factor(as.character(meta$organ), levels = organ_order)
if (any(is.na(meta$organ))) {
  stop("Unexpected organ labels: ", paste(unique(meta$organ[is.na(meta$organ)]), collapse = ", "))
}

in_regulon <- NA
if (file.exists(pairs_path)) {
  pairs <- read.delim(pairs_path, stringsAsFactors = FALSE, check.names = FALSE)
  if (all(c("TF", "target_gene") %in% names(pairs))) {
    in_regulon <- any(pairs$TF == tf & pairs$target_gene == tg)
  }
}

df <- data.frame(
  metacell_id = cells,
  tf_expr = as.numeric(expr[, tf]),
  target_expr = as.numeric(expr[, tg]),
  organ = meta$organ,
  stringsAsFactors = FALSE
)

cor_one <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  n <- sum(ok)
  n_tf_pos <- sum(x[ok] > 0)
  n_tg_pos <- sum(y[ok] > 0)
  if (n < 3L || sd(x[ok]) == 0 || sd(y[ok]) == 0) {
    return(data.frame(
      n = n, n_tf_detected = n_tf_pos, n_target_detected = n_tg_pos,
      pearson = NA_real_, pearson_p = NA_real_,
      spearman = NA_real_, spearman_p = NA_real_,
      status = if (n < 3L) "TOO_FEW" else "ZERO_VARIANCE",
      stringsAsFactors = FALSE
    ))
  }
  pt <- suppressWarnings(cor.test(x[ok], y[ok], method = "pearson"))
  st <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  data.frame(
    n = n, n_tf_detected = n_tf_pos, n_target_detected = n_tg_pos,
    pearson = unname(pt$estimate), pearson_p = pt$p.value,
    spearman = unname(st$estimate), spearman_p = st$p.value,
    status = "OK",
    stringsAsFactors = FALSE
  )
}

rows <- list()
overall <- cor_one(df$tf_expr, df$target_expr)
overall$organ <- "All"
rows[[1]] <- overall
for (i in seq_along(organ_order)) {
  og <- organ_order[[i]]
  sub <- df[df$organ == og, , drop = FALSE]
  one <- cor_one(sub$tf_expr, sub$target_expr)
  one$organ <- og
  rows[[i + 1L]] <- one
}
res <- do.call(rbind, rows)
res$TF <- tf
res$target <- tg
res$in_motif_supported_regulon_pairs <- in_regulon
res <- res[, c(
  "TF", "target", "organ", "n", "n_tf_detected", "n_target_detected",
  "pearson", "pearson_p", "spearman", "spearman_p", "status",
  "in_motif_supported_regulon_pairs"
)]
res$organ <- factor(res$organ, levels = c("All", organ_order))
res <- res[order(res$organ), , drop = FALSE]

fmt_p <- function(p) {
  ifelse(is.na(p), "NA",
         ifelse(p < 2.2e-16, "<2.2e-16", format(p, digits = 2, scientific = TRUE)))
}
fmt_r <- function(r) ifelse(is.na(r), "NA", sprintf("%.3f", r))

label_df <- res[res$organ != "All", , drop = FALSE]
label_df$organ <- factor(as.character(label_df$organ), levels = organ_order)
label_df$lab <- paste0(
  "Pearson r = ", fmt_r(label_df$pearson), "\n",
  "Spearman rho = ", fmt_r(label_df$spearman), "\n",
  "n = ", label_df$n
)

df$organ <- factor(as.character(df$organ), levels = organ_order)

p_facet <- ggplot(df, aes(tf_expr, target_expr)) +
  geom_point(aes(color = organ), size = 0.55, alpha = 0.65, stroke = 0) +
  geom_smooth(method = "lm", se = FALSE, color = "grey20", linewidth = 0.4) +
  geom_text(
    data = label_df,
    aes(x = -Inf, y = Inf, label = lab),
    hjust = -0.05, vjust = 1.1, size = 3, inherit.aes = FALSE
  ) +
  facet_wrap(~organ, ncol = 4, scales = "free") +
  scale_color_manual(values = organ_cols, guide = "none") +
  labs(
    title = paste0(tf, "  vs  ", tg, "  by organ"),
    subtitle = paste0(
      "Overall Pearson r = ", fmt_r(overall$pearson),
      " (p ", fmt_p(overall$pearson_p), "), Spearman rho = ", fmt_r(overall$spearman),
      " (p ", fmt_p(overall$spearman_p), "), n = ", overall$n,
      if (isTRUE(in_regulon)) ". This pair is in the motif-supported regulon pairs."
      else if (identical(in_regulon, FALSE)) ". This pair is not in the motif-supported regulon pairs."
      else ""
    ),
    x = paste0(tf, " expression"),
    y = paste0(tg, " expression"),
    caption = "Each panel is one organ. Correlation is computed among metacells within that organ. Unknown cell types stay in their organ."
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(size = 9),
    plot.caption = element_text(hjust = 0, size = 8),
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey95", color = NA)
  )

bar <- res[as.character(res$organ) != "All", , drop = FALSE]
bar$organ <- factor(as.character(bar$organ), levels = organ_order)
long <- rbind(
  data.frame(organ = bar$organ, method = "Pearson", r = bar$pearson, stringsAsFactors = FALSE),
  data.frame(organ = bar$organ, method = "Spearman", r = bar$spearman, stringsAsFactors = FALSE)
)
long$method <- factor(long$method, levels = c("Pearson", "Spearman"))

p_bar <- ggplot(long, aes(organ, r, fill = method)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.68, na.rm = TRUE) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  scale_fill_manual(values = c(Pearson = "#4C78A8", Spearman = "#F58518"), name = NULL) +
  coord_cartesian(ylim = c(-1, 1)) +
  labs(
    title = paste0("Within-organ correlation: ", tf, "  vs  ", tg),
    x = NULL,
    y = "Correlation",
    caption = "Bars are correlations among metacells inside each organ, not correlations of organ means."
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    plot.caption = element_text(hjust = 0, size = 8),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 30, hjust = 1)
  )

stub <- file.path(pair_dir, paste0(safe_name(tf), "_vs_", safe_name(tg)))
ggsave(paste0(stub, "_by_organ_scatter.png"), p_facet, width = 12, height = 6.6, dpi = 300)
ggsave(paste0(stub, "_by_organ_scatter.pdf"), p_facet, width = 12, height = 6.6)
ggsave(paste0(stub, "_by_organ_correlation.png"), p_bar, width = 8.2, height = 5.2, dpi = 300)
ggsave(paste0(stub, "_by_organ_correlation.pdf"), p_bar, width = 8.2, height = 5.2)

write.table(res, file.path(pair_dir, "organ_correlation.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("TF: ", tf, "\n", sep = "")
cat("gene: ", tg, "\n", sep = "")
cat("in motif-supported regulon pairs: ", in_regulon, "\n", sep = "")
cat("output: ", pair_dir, "\n\n", sep = "")
print(res[, c("organ", "n", "pearson", "pearson_p", "spearman", "spearman_p", "status")],
      row.names = FALSE)
