# 59E1。每次在原始数据上重设权重或范围，单独计算器官均值和 RSS，不改第 35、39 步。
source("08_sample_audit/step59/scripts/rss_functions.R")
run <- commandArgs(TRUE)
if (length(run) != 1 || !grepl("^[A-Za-z0-9_-]+$", run)) stop("用法 59e_sensitivity.R 运行名")
root <- "08_sample_audit/step59"
out <- file.path(root, "sensitivity", run)
require_new(out)
d <- read_rice()
m <- d$meta
pair <- d$pairs
small <- pmin(pair$n_metacells_Rep1,pair$n_metacells_Rep2)[d$index] < 3
known <- m$is_unknown_cell_type == "FALSE"
other <- m$organ != "Flag_Leaf"
six <- !m$organ %in% c("Tiller_Bud","Spikelet")
all_mc <- rep(TRUE, nrow(m))
use <- list(sample_equal = all_mc, type_equal = all_mc, no_flag = other, known = known,
            min3 = !small, combined = other & known & !small, six_organs = six,
            six_Rep1 = six & m$replicate == "Rep1", six_Rep2 = six & m$replicate == "Rep2")
reference <- read_matrix("06_downstream/organ_activity/rice/organ_mean.tsv")
original <- read.delim(file.path(root, "activity", run, "activity.tsv"))
stopifnot(sum(!known) == 57, sum(small) == 12, nrow(original) == 1120,
          !anyDuplicated(original[c("organ","regulon")]))

scores <- info <- means <- selections <- list()
for (name in names(use)) {
  keep <- use[[name]]
  x <- droplevels(m[keep, ])
  a <- d$auc[keep, ]
  # 两项加权对照均保持每个器官的总权重。其他对照仍是一个 metacell 一票。
  w <- rep(1, nrow(x))
  if (name %in% c("sample_equal","type_equal")) {
    n <- ave(w, x$organ, FUN = sum)
    if (name == "sample_equal") w <- n / (2 * ave(w, x$sample, FUN = sum))
    if (name == "type_equal") {
      k <- ave(w, x$sample, x$cell_type, FUN = sum)
      types <- ave(1/k, x$sample, FUN = sum)
      w <- n / (2 * types * k)
    }
    stopifnot(max(abs(as.numeric(tapply(w, x$organ, sum)) - as.numeric(table(x$organ)))) < 1e-9)
  }
  scores[[name]] <- score_rss(a, x, name, w)
  info[[name]] <- data.frame(scenario = name, cells = sum(x$n_cells), metacells = nrow(x),
      samples = length(unique(x$sample)), organs = nlevels(x$organ), cell_groups = nlevels(x$cell_group),
      organ_types = nrow(unique(x[c("organ","cell_type")])), zero_sum = sum(colSums(a) == 0))
  # 六器官的两个拆分只用于分重复 RSS 核对。
  if (name %in% c("six_Rep1","six_Rep2")) next
  avg <- sapply(levels(x$organ), function(o) {
    j <- x$organ == o
    colSums(a[j, ] * w[j])/sum(w[j])
  })
  ids <- rownames(avg)
  stopifnot(identical(ids, rownames(reference)))
  means[[name]] <- data.frame(scenario = name, organ = rep(colnames(avg), each = nrow(avg)),
      regulon = rep(ids, ncol(avg)), mean_auc = c(avg), change = c(avg - reference[,colnames(avg)]))
  if (name %in% c("sample_equal","type_equal")) {
    check <- merge(means[[name]], original, by = c("organ","regulon"))
    stopifnot(nrow(check) == 1120, max(abs(check$mean_auc - check[[name]])) < 1e-12)
  }
  s <- apply(avg, 1, sd)
  ord <- order(-s, ids)
  selections[[name]] <- data.frame(scenario = name, regulon = ids, sd_organ = s,
      rank = match(seq_along(ids), ord[s[ord] > 0]))
  cat(name, nrow(x), "metacells\n")
}
save_result(out, function(folder) {
  write_tsv(do.call(rbind, info), file.path(folder, "scenarios.tsv"))
  write_tsv(do.call(rbind, scores), file.path(folder, "scores.tsv"))
  write_tsv(do.call(rbind, means), file.path(folder, "organ_mean.tsv"))
  write_tsv(do.call(rbind, selections), file.path(folder, "selection.tsv"))
})
cat("PASS 59E1 RSS settings", length(scores), "organ mean settings", length(means), "\n")
