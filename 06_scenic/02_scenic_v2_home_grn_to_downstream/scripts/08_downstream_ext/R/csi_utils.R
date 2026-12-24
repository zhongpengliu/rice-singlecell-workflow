# CSI：忠实移植参照 R/tf_module_utils.R 与 scripts/05_tf_modules.R 方法 2 的计算公式。
# 参照原函数依赖全局变量 pccMat；这里改为显式传入，计算式不变：
#   delta = pcc(r1, r2)
#   N = sum(pcc(r1, others) < delta) + sum(pcc(r2, others) < delta)
#   M = length(others) * 2
#   CSI = N / M
# 层次聚类与参照相同：hclust(dist(1 - csiMat), method = "complete")。
# 注意是 dist() 默认欧氏距离作用在 (1-csiMat) 的行上，不是 as.dist(1-csiMat)。

csi_one_pair <- function(pccMat, r1, r2) {
  delta <- pccMat[r1, r2]
  r.others <- setdiff(colnames(pccMat), c(r1, r2))
  N <- sum(pccMat[r1, r.others] < delta) + sum(pccMat[r2, r.others] < delta)
  M <- length(r.others) * 2
  N / M
}

calc_csi_matrix <- function(pccMat, cores = 1) {
  regs <- rownames(pccMat)
  stopifnot(identical(regs, colnames(pccMat)))
  one_row <- function(i) {
    sapply(regs, function(j) csi_one_pair(pccMat, i, j))
  }
  if (cores > 1) {
    csiMat <- do.call(rbind, parallel::mclapply(regs, one_row, mc.cores = cores))
  } else {
    csiMat <- do.call(rbind, lapply(regs, one_row))
  }
  rownames(csiMat) <- regs
  colnames(csiMat) <- regs
  csiMat
}

cluster_csi <- function(csiMat) {
  stats::hclust(stats::dist(1 - csiMat), method = "complete")
}
