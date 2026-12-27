# 只读基因表达。hdf5r 读回的是 metacell × 基因，按 Gene 查找所需列。
read_expression <- function(path, wanted) {
  h <- hdf5r::H5File$new(path, mode = "r")
  on.exit(h$close_all())
  genes <- as.character(h[["row_attrs/Gene"]][])
  cells <- as.character(h[["col_attrs/CellID"]][])
  m <- h[["matrix"]]
  if (anyDuplicated(genes) || anyDuplicated(cells) || !all(m$dims == c(length(cells), length(genes))))
    stop("Loom 的编号或矩阵方向异常。")
  ix <- match(unique(wanted), genes)
  if (anyNA(ix)) stop("Loom 中找不到 ", unique(wanted)[which(is.na(ix))[1]])
  # 多基因扫描顺序读取，避免在 HDF5 对大量离散列反复寻址。
  if (length(ix) > 100) {
    x <- m[, , drop = FALSE]
    x <- x[, ix, drop = FALSE]
  } else {
    ix <- sort(ix)
    x <- m[, ix, drop = FALSE]
  }
  dimnames(x) <- list(cells, genes[ix])
  if (!all(is.finite(x)) || min(x) < 0) stop("表达值异常。")
  x
}

# 仅作描述。metacell 共享生物学样本，名义 P 值不能用来判断调控成立。
cor_pair <- function(x, y, min_n) {
  z <- c(n = length(x), tf_detected = sum(x > 0), target_detected = sum(y > 0),
         mean_tf = mean(x), mean_target = mean(y), pearson = NA_real_, pearson_p = NA_real_,
         spearman = NA_real_, spearman_p = NA_real_)
  if (length(x) < min_n || sd(x) == 0 || sd(y) == 0) return(z)
  p <- cor.test(x, y, method = "pearson")
  s <- cor.test(x, y, method = "spearman", exact = FALSE)
  z[6:9] <- c(p$estimate, p$p.value, s$estimate, s$p.value)
  z
}
