# Scan motif-supported TF-target pairs (07 summary) for metacell expression correlation.
# Uses the pySCENIC input loom (already filtered/normalized). No overwrite of official 01-05 dirs.
# Run: Rscript 01_scan_tf_target_cor.R

suppressPackageStartupMessages({
  library(hdf5r)
})

pairs_path <- "/public/home/liuzhongpeng/scenic_v2_home/07_downstream/02_summary/run_01_seed42/04_regulon_TF_target_pairs.tsv"
loom_path <- "/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/03_expression/01_metacells/05_expression_for_scenic.loom"
meta_path <- "/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/03_expression/01_metacells/02_metacell_metadata.tsv"
out_dir <- "/public/home/liuzhongpeng/scenic_v2_home/08_downstream_ext/run_01_seed42/tf_target_correlation_examples"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

exclude_tf <- c("LOC-Os01g62310", "LOC-Os04g23910")

pairs <- read.delim(pairs_path, stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(all(c("regulon", "TF", "target_gene") %in% names(pairs)))
pairs$self <- pairs$TF == pairs$target_gene
pairs$excluded_zero_var_tf <- pairs$TF %in% exclude_tf

f <- H5File$new(loom_path, mode = "r")
on.exit(try(f$close_all(), silent = TRUE), add = TRUE)
mat_ds <- f[["matrix"]]
genes <- f[["row_attrs"]][["Gene"]][]
cells <- f[["col_attrs"]][["CellID"]][]
# Confirm orientation: first dim matches cells, second matches genes.
if (!(length(cells) == mat_ds$dims[1] && length(genes) == mat_ds$dims[2])) {
  stop("Unexpected loom orientation: matrix ", paste(mat_ds$dims, collapse = "x"),
       " CellID=", length(cells), " Gene=", length(genes))
}

needed <- unique(c(pairs$TF, pairs$target_gene))
present <- needed[needed %in% genes]
missing <- setdiff(needed, genes)
write.table(
  data.frame(gene = missing, stringsAsFactors = FALSE),
  file.path(out_dir, "genes_in_pairs_missing_from_loom.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

idx <- match(present, genes)
# Read only needed gene columns (cells x selected genes).
expr <- mat_ds[, idx, drop = FALSE]
colnames(expr) <- present
rownames(expr) <- cells

meta <- read.delim(meta_path, stringsAsFactors = FALSE, check.names = FALSE)
if (!setequal(meta$metacell_id, cells)) {
  stop("loom CellID set does not match metadata metacell_id")
}

cor_one <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  n <- sum(ok)
  if (n < 10L || sd(x[ok]) == 0 || sd(y[ok]) == 0) {
    return(c(n = n, n_tf_pos = sum(x > 0, na.rm = TRUE), n_tg_pos = sum(y > 0, na.rm = TRUE),
             pearson = NA_real_, pearson_p = NA_real_,
             spearman = NA_real_, spearman_p = NA_real_,
             mean_tf = mean(x, na.rm = TRUE), mean_tg = mean(y, na.rm = TRUE)))
  }
  pt <- suppressWarnings(cor.test(x[ok], y[ok], method = "pearson"))
  st <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  c(n = n,
    n_tf_pos = sum(x[ok] > 0),
    n_tg_pos = sum(y[ok] > 0),
    pearson = unname(pt$estimate),
    pearson_p = pt$p.value,
    spearman = unname(st$estimate),
    spearman_p = st$p.value,
    mean_tf = mean(x[ok]),
    mean_tg = mean(y[ok]))
}

res <- vector("list", nrow(pairs))
for (i in seq_len(nrow(pairs))) {
  tf <- pairs$TF[i]
  tg <- pairs$target_gene[i]
  if (!(tf %in% colnames(expr)) || !(tg %in% colnames(expr))) {
    res[[i]] <- c(n = NA, n_tf_pos = NA, n_tg_pos = NA,
                  pearson = NA, pearson_p = NA, spearman = NA, spearman_p = NA,
                  mean_tf = NA, mean_tg = NA)
  } else {
    res[[i]] <- cor_one(expr[, tf], expr[, tg])
  }
  if (i %% 2000L == 0L) message("scanned ", i, " / ", nrow(pairs))
}
stats <- as.data.frame(do.call(rbind, res))
out <- cbind(pairs, stats, stringsAsFactors = FALSE)
out$in_loom <- (!is.na(out$n))
write.table(out, file.path(out_dir, "all_pair_expression_correlations.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

ok <- subset(out, !self & !excluded_zero_var_tf & in_loom & is.finite(pearson) & is.finite(spearman))
ok <- ok[order(-ok$pearson), ]
write.table(ok, file.path(out_dir, "candidate_pairs_ranked_pearson.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

info <- data.frame(
  n_pairs = nrow(pairs),
  n_self = sum(pairs$self),
  n_excluded_zero_var_tf = sum(pairs$excluded_zero_var_tf),
  n_genes_needed = length(needed),
  n_genes_in_loom = length(present),
  n_genes_missing = length(missing),
  n_scored = nrow(ok),
  loom = loom_path,
  pairs = pairs_path,
  expr_note = "Values taken from 05_expression_for_scenic.loom matrix (pySCENIC input; non-integer, already normalized). Pearson/Spearman on these values, n=3520 metacells.",
  stringsAsFactors = FALSE
)
write.table(info, file.path(out_dir, "scan_run_info.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
message("wrote ", out_dir, " n_scored=", nrow(ok))
