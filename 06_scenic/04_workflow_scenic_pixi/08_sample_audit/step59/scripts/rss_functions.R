# 59D、59E 共用第 39 步的 RSS 公式和排序规则。w 为 1 时保持原算法。
source("08_sample_audit/step58/scripts/read_rice.R")
score_rss <- function(a, m, scenario, w = rep(1, nrow(m))) {
  stopifnot(identical(rownames(a), m$metacell_id), length(w) == nrow(a), all(is.finite(w)), all(w > 0))
  groups <- list(organ = droplevels(m$organ), cell_type = droplevels(m$cell_group))
  total <- colSums(a)
  by_label <- function(grouping) {
    g <- groups[[grouping]]
    do.call(rbind, lapply(levels(g), function(k) {
      mask <- g == k
      y <- as.numeric(mask) * w
      score <- vapply(seq_len(ncol(a)), function(j) {
        if (total[j] == 0) return(NA_real_)
        x <- a[, j] * w
        unname(suppressMessages(1 - philentropy::JSD(rbind(x, y), unit="log2", est.prob="empirical")))
      }, numeric(1))
      stopifnot(identical(is.na(score), unname(total == 0)), all(is.finite(score[total > 0])))
      ids <- colnames(a)
      ix <- order(-score, ids, na.last = TRUE)
      positive <- colSums(a[mask, , drop = FALSE] > 0)
      data.frame(scenario, grouping, group = k, n_metacells = sum(mask), regulon = ids[ix],
                 positive_mc = unname(positive[ix]), RSS = score[ix],
                 rank = ifelse(is.finite(score[ix]), seq_along(ix), NA_integer_))
    }))
  }
  do.call(rbind, lapply(names(groups), by_label))
}

# 只比较两边都有的组。排序相关使用共同有效的分数，近零浮点误差按并列处理。
rss_key <- c("grouping","group","regulon")
compare_rss <- function(left, right) {
  p <- merge(left, right, by = rss_key, suffixes = c("_a", "_b"))
  stopifnot(!anyDuplicated(p[rss_key]), nrow(p) > 0)
  rows <- split(p, list(p$grouping, p$group), drop = TRUE)
  do.call(rbind, lapply(rows, function(x) {
    a <- x$rank_a
    b <- x$rank_b
    overlap <- function(k) sum(a <= k & b <= k, na.rm = TRUE)
    valid <- is.finite(x$RSS_a) & is.finite(x$RSS_b)
    stopifnot(nrow(x) == 140, sum(valid) >= 10)
    rho <- cor(round(x$RSS_a[valid], 10), round(x$RSS_b[valid], 10), method = "spearman")
    data.frame(left = x$scenario_a[1], right = x$scenario_b[1], grouping = x$grouping[1],
               group = x$group[1], n_left = x$n_metacells_a[1], n_right = x$n_metacells_b[1],
               comparable = sum(valid), spearman = rho, same_top1 = overlap(1) == 1,
               common_top5 = overlap(5), common_top10 = overlap(10))
  }))
}

# 直接核对完整数据下的原分数与名次，零和列必须保持 NA。
check_original <- function(full) {
  old <- read.delim("06_downstream/rss/rice/rss_ranks.tsv")
  z <- merge(full, old, by = rss_key, suffixes = c("", "_old"))
  stopifnot(nrow(full) == 5460, nrow(old) == nrow(full), nrow(z) == nrow(full),
            !anyDuplicated(z[rss_key]), all(z$n_metacells == z$n_metacells_old),
            identical(is.na(z$RSS), is.na(z$RSS_old)), max(abs(z$RSS - z$RSS_old), na.rm = TRUE) < 1e-9,
            identical(as.integer(z$rank), as.integer(z$rank_old)))
}
