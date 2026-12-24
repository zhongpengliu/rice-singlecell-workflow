# 输入：模块 10 的 metacell AUC 和模块 06 的 metadata。每个 metacell 等权。
# 输出：各器官内的 regulon 特异性排名、平均 AUC 和 metacell 数。见 organ_RSS.tsv。
args <- commandArgs(trailingOnly = TRUE)
source(file.path(Sys.getenv("SCENIC_PROJECT_ROOT"), "modules/config_utils.R"))
cfg <- read_workflow_config(args[1])
out <- cfg$outputs$organ_rss
if (file.exists(out)) stop("输出目录已存在：", out)
auc <- as.matrix(read.csv(cfg$inputs$auc, row.names = 1, check.names = FALSE))
meta <- read.csv(cfg$inputs$metadata, row.names = 1, check.names = FALSE)
stopifnot(setequal(rownames(auc), rownames(meta)), !anyDuplicated(colnames(auc)),
          is.numeric(auc), all(is.finite(auc)), all(auc >= 0))
meta <- meta[rownames(auc), , drop = FALSE]
# 旧版没有 organ 列，器官名存储在最后一个 .METACELL_编号 的左侧。
organ <- meta$organ
if (is.null(organ)) {
  suffix <- "\\.METACELL_[0-9]+$"
  stopifnot(all(grepl(suffix, rownames(meta))))
  organ <- sub(suffix, "", rownames(meta))
}
stopifnot(all(organ %in% unlist(cfg$parameters$organ_order)), length(unique(organ)) >= 2)

# 与 pySCENIC 0.12.1 的 RSS 一致，使用自然对数和 Jensen–Shannon 距离。
kl <- function(p, middle) {
  keep <- p > 0
  sum(p[keep] * log(p[keep] / middle[keep]))
}
score <- function(x, q) {
  if (sum(x) == 0) return(NA_real_)
  p <- x / sum(x)
  middle <- (p + q) / 2
  1 - sqrt(max(0, (kl(p, middle) + kl(q, middle)) / 2))
}
ranks <- lapply(unique(organ), function(g) {
  inside <- organ == g
  rss <- apply(auc, 2, score, q = inside / sum(inside))
  tab <- data.frame(organ = g, regulon = colnames(auc), n_metacells = sum(inside),
                    mean_AUC = colMeans(auc[inside, , drop = FALSE]), RSS = rss,
                    rank_in_organ = rank(-rss, ties.method = "min", na.last = "keep"))
  tab[order(tab$rank_in_organ, tab$regulon), ]
})
if (!dir.create(out, recursive = TRUE)) stop("无法创建目录：", out)
write.table(do.call(rbind, ranks), file.path(out, "organ_RSS.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
