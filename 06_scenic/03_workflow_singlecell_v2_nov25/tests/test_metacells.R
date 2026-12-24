# 合成测试：只构造小矩阵，不读取真实 RDS。
# 检查分组、守恒和重复映射；通过不等于真实数据或科学方案已验收。
args <- commandArgs(trailingOnly = TRUE)
root <- args[1]
source(file.path(root, "modules/06_metacells/makeMetaCells.R"))
library(Matrix)
set.seed(1)

# 一、覆盖小层、整除和有余数的容量边界，并检查可重复性。
checks <- character()
for (n in c(1, 9, 10, 29, 30, 31, 60, 61, 80, 136)) {
  x <- matrix(rnorm(n * 4), nrow = n)
  a <- local_balanced_partition(x, 30, 10)
  b <- local_balanced_partition(x, 30, 10)
  stopifnot(
    identical(a, b),
    length(a) == n,
    all(a > 0),
    sum(table(a)) == n,
    max(table(a)) - min(table(a)) <= 1
  )
  checks <- c(checks, paste0("balanced_deterministic_n", n))
}

# 二、检查成员唯一、不跨层，以及逐基因原始 counts 守恒。
n <- 80
ids <- paste0("cell", seq_len(n))
counts <- Matrix(matrix(sample(0:9, 7 * n, replace = TRUE), 7, n), sparse = TRUE)
dimnames(counts) <- list(paste0("g", 7:1), ids)
meta <- data.frame(
  organ = "Root",
  cell_type = rep(c("X", "Y"), each = 40),
  replicate = rep(rep(c("r1", "r2"), each = 20), 2),
  row.names = ids
)
coords <- matrix(rnorm(n * 4), nrow = n, dimnames = list(ids, NULL))
z <- makeMetaCells(counts, meta, coords)
stopifnot(
  nrow(z$members) == n,
  !anyDuplicated(z$members$cell_id),
  identical(rownames(z$mat), rownames(counts)),
  all(rowSums(z$mat) == Matrix::rowSums(counts))
)
for (g in unique(z$members$metacell_id))
  stopifnot(nrow(unique(z$members[
    z$members$metacell_id == g,
    c("organ", "cell_type", "replicate")
  ])) == 1)
checks <- c(
  checks,
  "no_cross_group",
  "no_duplicate_or_lost_cells",
  "counts_conserved",
  "gene_order_preserved"
)

small <- makeMetaCells(counts[, 1:9], meta[1:9, ], coords[1:9, ])
stopifnot(
  nrow(small$members) == 9,
  all(!small$members$retained),
  sum(small$mat) == sum(counts[, 1:9])
)
checks <- c(checks, "small_group_flagged_not_dropped")

# Positive-depth conservation under gene reorder remains exact.
z2 <- makeMetaCells(counts[7:1, ], meta, coords)
stopifnot(
  identical(rownames(z2$mat), rownames(counts)[7:1]),
  all(z2$mat[rownames(z$mat), ] == z$mat)
)
checks <- c(checks, "permuted_gene_order_safe")
for (s in checks)
  cat("PASS", s, "\n")
cat("R_SYNTHETIC_CHECKS", length(checks), "\n")

# 三、同一真实生物重复可包含多个技术文库；未确认的映射仍须失败。
mp <- data.frame(
  sample = c("lib1", "lib2"),
  organ = "Root",
  biological_replicate = "bio1",
  biological_independence_confirmed = "yes"
)
stopifnot(identical(
  map_biological_replicates(c("lib1", "lib2"), "Root", mp),
  c("bio1", "bio1")
))
cat("PASS technical_libraries_not_forced_independent\n")
mp$biological_independence_confirmed <- "no"
stopifnot(inherits(
  try(map_biological_replicates("lib1", "Root", mp), silent = TRUE),
  "try-error"
))
cat("PASS unconfirmed_biological_rep_blocked\n")
cat("R_SYNTHETIC_CHECKS_FINAL 18\n")
