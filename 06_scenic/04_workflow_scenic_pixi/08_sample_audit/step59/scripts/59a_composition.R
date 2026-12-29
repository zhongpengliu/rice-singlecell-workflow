# 59A。按第 26 步的原始标签统计样本构成，分别计算细胞和 metacell 占比。
source("06_downstream/scripts/io.R")
run <- commandArgs(TRUE)
if (length(run) != 1 || !grepl("^[A-Za-z0-9_-]+$", run)) stop("用法 59a_composition.R 运行名")
out <- file.path("08_sample_audit/step59/composition", run)
require_new(out)
m <- read.delim("03_expression/metacells/rice/metacells.tsv")
flow <- read.delim("08_sample_audit/coverage/rice/flow.tsv")
pairs <- read.delim("08_sample_audit/step58/pairs/rice/pairs.tsv")
stopifnot(nrow(m) == 3522, !anyDuplicated(m$metacell_id), sum(m$n_cells) == 115395,
          all(m$n_cells > 0), nrow(flow) == 16, !anyDuplicated(flow$sample),
          setequal(m$sample, flow$sample), all(m$sample == paste(m$organ, m$replicate, sep = "_")),
          nrow(pairs) == 56, !anyDuplicated(pairs[c("organ","cell_type")]))
m$n_mc <- 1L
groups <- aggregate(cbind(n_cells,n_mc) ~ organ + sample + replicate + cell_type + is_unknown_cell_type, m, sum)
totals <- aggregate(cbind(n_cells,n_mc) ~ organ + sample + replicate, groups, sum)
totals$n_types <- as.integer(table(groups$sample)[totals$sample])
i <- match(totals$sample, flow$sample)
stopifnot(nrow(totals) == 16, nrow(groups) == 112, all(table(totals$organ, totals$replicate) == 1),
          all(totals$n_cells == flow$step26[i]), all(totals$n_mc == flow$metacells[i]),
          all(totals$n_types == flow$cell_types[i]), all(totals$organ == flow$organ[i]),
          all(totals$replicate == flow$replicate[i]))

# 同一器官某个类型若任一重复不足 3 个 metacell，两边均标记，当前不剔除。
k <- match(paste(groups$organ, groups$cell_type), paste(pairs$organ, pairs$cell_type))
stopifnot(!anyNA(k), all(tabulate(k, 56) == 2), all(groups$is_unknown_cell_type == pairs$is_unknown_cell_type[k]))
for (r in c("Rep1","Rep2")) {
  j <- groups$replicate == r
  stopifnot(all(tabulate(k[j], 56) == 1), all(groups$n_cells[j] == pairs[[paste0("n_cells_",r)]][k[j]]),
            all(groups$n_mc[j] == pairs[[paste0("n_metacells_",r)]][k[j]]))
}
groups$small_pair <- pairs$small[k]
s <- match(groups$sample, totals$sample)
groups$cell_share <- groups$n_cells / totals$n_cells[s]
groups$mc_share <- groups$n_mc / totals$n_mc[s]
groups$mc_minus_cell_pp <- 100 * (groups$mc_share - groups$cell_share)
groups <- groups[order(groups$organ, groups$replicate, groups$cell_type), ]
save_result(out, function(folder) {
  write_tsv(totals, file.path(folder, "samples.tsv"))
  write_tsv(groups, file.path(folder, "composition.tsv"))
})
cat("PASS 59A samples", nrow(totals), "groups", nrow(groups), "cells", sum(groups$n_cells),
    "metacells", sum(groups$n_mc), "\n")
