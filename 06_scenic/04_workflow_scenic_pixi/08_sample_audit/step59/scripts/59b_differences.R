# 59B。按器官逐对比较组成。份额差用百分点，方向是 Rep2 减 Rep1。
source("06_downstream/scripts/io.R")
run <- commandArgs(TRUE)
if (length(run) != 1 || !grepl("^[A-Za-z0-9_-]+$", run)) stop("用法 59b_differences.R 运行名")
root <- "08_sample_audit/step59"
out <- file.path(root, "differences", run)
require_new(out)
x <- read.delim(file.path(root, "composition", run, "composition.tsv"))
key <- c("organ", "cell_type")
stopifnot(nrow(x) == 112, !anyDuplicated(x[c(key,"replicate")]),
          all(x$sample == paste(x$organ, x$replicate, sep = "_")))
cols <- c(key, "cell_share", "mc_share")
d <- merge(x[x$replicate == "Rep1", cols], x[x$replicate == "Rep2", cols],
           by = key, suffixes = c("1","2"))
stopifnot(nrow(d) == 56)
d$cell_change_pp <- 100 * (d$cell_share2 - d$cell_share1)
d$mc_change_pp <- 100 * (d$mc_share2 - d$mc_share1)

# 总变差距离 TV 为所有份额绝对差之和的一半。JSD 使用以 2 为底的对数。
jsd <- function(p, q) {
  stopifnot(all(p > 0), all(q > 0), abs(sum(p)-1) < 1e-10, abs(sum(q)-1) < 1e-10)
  mid <- (p + q)/2
  sum(p * log2(p/mid) + q * log2(q/mid))/2
}
summary <- do.call(rbind, lapply(split(d, d$organ), function(z) {
  j <- which.max(abs(z$cell_change_pp))
  k <- which.max(abs(z$mc_change_pp))
  data.frame(organ = z$organ[1], types = nrow(z),
             cell_tv = sum(abs(z$cell_change_pp))/200, mc_tv = sum(abs(z$mc_change_pp))/200,
             cell_jsd = jsd(z$cell_share1, z$cell_share2), mc_jsd = jsd(z$mc_share1, z$mc_share2),
             largest_cell_type = z$cell_type[j], cell_change_pp = z$cell_change_pp[j],
             largest_mc_type = z$cell_type[k], mc_change_pp = z$mc_change_pp[k])
}))
summary <- summary[order(-summary$cell_tv), ]
save_result(out, function(folder) {
  write_tsv(d, file.path(folder, "by_type.tsv"))
  write_tsv(summary, file.path(folder, "by_organ.tsv"))
})
cat("PASS 59B pairs", nrow(d), "organs", nrow(summary), "largest cell TV", summary$organ[1],
    summary$cell_tv[1], "\n")
