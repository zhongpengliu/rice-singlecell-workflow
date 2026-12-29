# 59D。先复现第 39 步，再按器官内编号拆成两份图谱，比较 RSS 排名。
source("08_sample_audit/step59/scripts/rss_functions.R")
run <- commandArgs(TRUE)
if (length(run) != 1 || !grepl("^[A-Za-z0-9_-]+$", run)) stop("用法 59d_rss.R 运行名")
out <- file.path("08_sample_audit/step59/rss", run)
require_new(out)
d <- read_rice()
full <- score_rss(d$auc, d$meta, "full")
check_original(full)
one_rep <- function(rep_id) {
  i <- d$meta$replicate == rep_id
  score_rss(d$auc[i, ], d$meta[i, ], rep_id)
}
a <- one_rep("Rep1")
b <- one_rep("Rep2")
overlap <- rbind(compare_rss(full,a), compare_rss(full,b), compare_rss(a,b))
stopifnot(nrow(overlap) == 117)
# 每组原前 10 在两份图谱中各排第几。不能算 RSS 的行保留 NA。
top <- subset(full, rank <= 10, select = c(grouping,group,regulon,RSS,rank))
for (part in list(a,b)) {
  tab <- part[c(rss_key,"rank","RSS","positive_mc")]
  names(tab)[4:6] <- paste0(names(tab)[4:6], "_", part$scenario[1])
  top <- merge(top, tab, by = rss_key, all.x = TRUE)
}
top$both_top5 <- with(top, rank_Rep1 <= 5 & rank_Rep2 <= 5)
top$both_top10 <- with(top, rank_Rep1 <= 10 & rank_Rep2 <= 10)
top <- top[order(top$grouping,top$group,top$rank), ]
stopifnot(nrow(top) == 390)
save_result(out, function(folder) {
  write_tsv(rbind(full,a,b), file.path(folder, "scores.tsv"))
  write_tsv(overlap, file.path(folder, "overlap.tsv"))
  write_tsv(top, file.path(folder, "top10.tsv"))
})
cat("PASS 59D step 39 reproduced, groups", nrow(overlap)/3, "full top 10 in both",
    sum(top$both_top10, na.rm = TRUE), "/", nrow(top), "\n")
