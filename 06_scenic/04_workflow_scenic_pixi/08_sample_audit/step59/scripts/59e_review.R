# 59E2。把排名对照落到每组原 Top10 的具体 Regulon。不重跑上游。
source("08_sample_audit/step59/scripts/rss_functions.R")
run <- commandArgs(TRUE)
if (length(run) != 1 || !grepl("^[A-Za-z0-9_-]+$", run)) stop("用法 59e_review.R 运行名")
root <- "08_sample_audit/step59"
out <- file.path(root, "review", run)
require_new(out)
read_result <- function(folder, file) read.delim(file.path(root, folder, run, file))
rss <- read_result("rss", "scores.tsv")
full <- subset(rss, scenario == "full")
check_original(full)
tests <- read_result("sensitivity", "scores.tsv")
original <- subset(read_result("activity", "selection.tsv"), method == "metacell")
picks <- read_result("sensitivity", "selection.tsv")
core <- c("sample_equal","type_equal","no_flag","known","min3","combined")
pooled <- c(core, "six_organs")
extra <- c("six_Rep1","six_Rep2")
stopifnot(setequal(tests$scenario, c(pooled,extra)), setequal(rss$scenario, c("full","Rep1","Rep2")),
          !anyDuplicated(tests[c("scenario",rss_key)]), !anyDuplicated(rss[c("scenario",rss_key)]))
sets <- split(rbind(rss,tests), c(rss$scenario, tests$scenario))
contrasts <- lapply(pooled, function(s) compare_rss(full, sets[[s]]))
contrasts <- do.call(rbind, c(contrasts, list(compare_rss(sets$six_Rep1,sets$six_Rep2))))

# 名次缺失保持 NA。样本拆分和六种主对照都能评估，才判定是否始终入榜。
top <- subset(full, rank <= 10, select = c(grouping,group,regulon,rank,RSS))
main <- c("Rep1","Rep2",core)
for (s in c(main,"six_organs",extra)) {
  z <- sets[[s]][c(rss_key,"rank")]
  names(z)[4] <- paste0("rank_",s)
  top <- merge(top, z, by = rss_key, all.x = TRUE)
}
stopifnot(nrow(top) == 390)
r <- top[paste0("rank_",main)]
top$n_available <- rowSums(!is.na(r))
top$kept5 <- ifelse(top$rank <= 5 & top$n_available == length(main), apply(r,1,max) <= 5, NA)
top$kept10 <- ifelse(top$n_available == length(main), apply(r,1,max) <= 10, NA)
top <- top[order(top$grouping,top$group,top$rank), ]
part <- split(top, list(top$grouping,top$group), drop = TRUE)
by_group <- do.call(rbind, lapply(part, function(x) {
  both <- pmax(x$rank_Rep1,x$rank_Rep2)
  count_kept <- function(v) if (all(is.na(v))) NA_integer_ else sum(v, na.rm = TRUE)
  data.frame(grouping = x$grouping[1], group = x$group[1],
             both5 = sum(x$rank <= 5 & both <= 5, na.rm = TRUE), both10 = sum(both <= 10, na.rm = TRUE),
             evaluable5 = sum(!is.na(x$kept5)), kept5 = count_kept(x$kept5),
             evaluable10 = sum(!is.na(x$kept10)), kept10 = count_kept(x$kept10))
}))

# 原第 35 步跨器官入图名单，以及原第 39 步逐组入榜名单，两类统计分开列。
summary <- do.call(rbind, lapply(pooled, function(s) {
  z <- contrasts[contrasts$right == s, ]
  fit <- merge(original, picks[picks$scenario == s, ], by = "regulon")
  stopifnot(nrow(fit) == 140, !anyDuplicated(fit$regulon))
  data.frame(scenario = s, top6 = sum(fit$rank.x <= 6 & fit$rank.y <= 6, na.rm = TRUE),
             top30 = sum(fit$rank.x <= 30 & fit$rank.y <= 30, na.rm = TRUE),
             groups = nrow(z), same_top1 = sum(z$same_top1),
             common_top5 = sum(z$common_top5), common_top10 = sum(z$common_top10))
}))
save_result(out, function(folder) {
  write_tsv(summary, file.path(folder,"summary.tsv"))
  write_tsv(contrasts, file.path(folder,"overlap.tsv"))
  write_tsv(by_group, file.path(folder,"by_group.tsv"))
  write_tsv(top, file.path(folder,"top10.tsv"))
})
cat("PASS 59E2 original top10", nrow(top), "kept", sum(top$kept10, na.rm = TRUE),
    "evaluable", sum(!is.na(top$kept10)), "\n")
