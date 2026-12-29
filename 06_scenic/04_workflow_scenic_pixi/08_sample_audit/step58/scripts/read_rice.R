# 58A 与 58B 共用输入检查。沿用第 38 步的 AUC 读法和 Unknown 合并规则。
source("06_downstream/scripts/io.R")
read_rice <- function() {
  dat <- read_activity("04_network/aucell/rice/auc.csv", "03_expression/metacells/rice/metacells.tsv")
  m <- dat$meta
  m$n_cells <- as.integer(m$n_cells)
  f <- read.delim("08_sample_audit/coverage/rice/flow.tsv")
  p <- read.delim("08_sample_audit/coverage/rice/replicates.tsv")
  stopifnot(nrow(m) == 3522, ncol(dat$auc) == 140, sum(m$n_cells) == 115395,
            nrow(f) == 16, !anyDuplicated(f$sample), !anyDuplicated(f$RNA_GSM),
            all(table(f$organ, f$replicate) == 1), setequal(f$replicate, c("Rep1","Rep2")),
            nlevels(m$organ) == 8, nlevels(m$cell_group) == 31,
            all(m$sample == paste(m$organ, m$replicate, sep = "_")), setequal(m$sample, f$sample))
  for (i in seq_len(nrow(f))) {
    j <- m$sample == f$sample[i]
    stopifnot(all(m$organ[j] == f$organ[i]), all(m$replicate[j] == f$replicate[i]),
              sum(j) == f$metacells[i], sum(m$n_cells[j]) == f$step26[i])
  }
  # 按原始细胞类型匹配两次重复。建模时才用 cell_group。
  index <- match(paste(m$organ, m$cell_type), paste(p$organ, p$cell_type))
  stopifnot(nrow(p) == 56, !anyDuplicated(p[c("organ","cell_type")]), !anyNA(index),
            all(p$samples_present == 2), all(as.logical(p$is_unknown_cell_type[index]) ==
              (m$is_unknown_cell_type == "TRUE")))
  for (r in c("Rep1", "Rep2")) {
    j <- m$replicate == r
    stopifnot(all(tabulate(index[j], nrow(p)) == p[[paste0("n_metacells_", r)]]),
              all(rowsum(m$n_cells[j], index[j]) == p[[paste0("n_cells_", r)]]))
  }
  list(auc = dat$auc, meta = m, pairs = p, index = index)
}
