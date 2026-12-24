# 模块 06 辅助函数：重复映射、局部近等量分组和原始 counts 聚合。
# 输入：基因 × 细胞 counts、按细胞对齐的元数据和 PCA 坐标。
# 输出：聚合矩阵、逐细胞成员表，以及分组大小/来源纯度/几何半径。
# 边界：target 是配置初值；分组并非严格图连通或已证明的最优划分。

# 一、文库不自动等于生物重复；只接受已明确确认的映射。
# Source libraries are NOT assumed independent: explicit evidence-backed mapping required.
map_biological_replicates <- function(samples, organ, mapping) {
  required <- c(
    "sample",
    "organ",
    "biological_replicate",
    "biological_independence_confirmed"
  )
  if (!all(required %in% names(mapping)) || anyDuplicated(mapping$sample))
    stop("Invalid replicate mapping schema")

  i <- match(samples, mapping$sample)
  if (anyNA(i) || any(mapping$organ[i] != organ))
    stop("Source library/organ missing or mismatched")
  bio <- mapping$biological_replicate[i]
  if (
    anyNA(bio) || any(!nzchar(bio)) ||
      any(mapping$biological_independence_confirmed[i] != "yes")
  )
    stop("Biological replicate not evidence-confirmed")
  as.character(bio)
}

# 二、按确定性顺序选外围种子，再取尚未分配的近邻填充预定容量。
# Deterministic peripheral-seed nearest-neighbour capacity partition (not kmeans).
# No cross-stratum grouping; ALL cells receive one group including small flagged strata.
local_balanced_partition <- function(coords, target = 30L, minimum = 10L) {
  coords <- as.matrix(coords)
  n <- nrow(coords)
  stopifnot(
    n > 0L,
    ncol(coords) > 0L,
    all(is.finite(coords)),
    target >= 2L * minimum
  )

  # 容量只由当前层内细胞数确定；余数分配到前几个组，不改变原有规则。
  k <- max(1L, ceiling(n / target))
  caps <- rep(n %/% k, k)
  caps[seq_len(n %% k)] <- caps[seq_len(n %% k)] + 1L
  left <- seq_len(n)
  ans <- integer(n)

  for (j in seq_len(k)) {
    z <- coords[left, , drop = FALSE]
    center <- colMeans(z)
    seed <- left[which.max(rowSums(sweep(z, 2, center)^2))]
    distance <- rowSums(sweep(z, 2, coords[seed, ])^2)
    take <- left[order(distance, left)[seq_len(caps[j])]]
    ans[take] <- j
    left <- setdiff(left, take)
  }
  stopifnot(!length(left), all(ans > 0L))
  ans
}

# 三、按成员 ID 求原始 counts 的和；断言逐基因计数守恒。
aggregate_counts <- function(counts, ids) {
  stopifnot(ncol(counts) == length(ids), !anyNA(ids))
  levels <- sort(unique(ids))
  x <- do.call(
    cbind,
    lapply(levels, function(z) Matrix::rowSums(counts[, ids == z, drop = FALSE]))
  )
  dimnames(x) <- list(rownames(counts), levels)
  stopifnot(isTRUE(all.equal(
    as.numeric(Matrix::rowSums(counts)),
    as.numeric(rowSums(x)),
    tolerance = 0
  )))
  x
}

# 四、每个 organ × cell_type × replicate 层独立分组；每个细胞恰好一次。
makeMetaCells <- function(counts, metadata, coords, target = 30L, minimum = 10L) {
  stopifnot(
    identical(colnames(counts), rownames(metadata)),
    identical(rownames(coords), rownames(metadata))
  )
  if (!"sample" %in% names(metadata))
    metadata$sample <- metadata$replicate
  fields <- c("organ", "cell_type", "replicate")
  stopifnot(all(fields %in% names(metadata)), !anyNA(metadata[, fields]))
  if (any(!nzchar(as.matrix(metadata[, fields]))))
    stop("Missing grouping metadata")

  # JSON-free separator forbidden in values: deterministic and collision-free tuple grouping.
  if (any(grepl("\034", as.matrix(metadata[, fields]), fixed = TRUE)))
    stop("Invalid metadata separator")
  stratum <- do.call(paste, c(metadata[, fields], sep = "\034"))
  ids <- character(nrow(metadata))
  counter <- 0L
  for (g in sort(unique(stratum))) {
    ii <- which(stratum == g)
    ii <- ii[order(rownames(metadata)[ii])]
    group <- local_balanced_partition(coords[ii, , drop = FALSE], target, minimum)
    for (j in sort(unique(group))) {
      counter <- counter + 1L
      ids[ii[group == j]] <- sprintf("MC_%07d", counter)
    }
  }

  names(ids) <- rownames(metadata)
  out <- aggregate_counts(counts, ids)
  members <- cbind(
    data.frame(
      cell_id = rownames(metadata),
      metacell_id = ids,
      row.names = NULL
    ),
    metadata[, c(fields, "sample"), drop = FALSE]
  )
  n <- table(ids)
  members$n_cells <- as.integer(n[ids])
  members$retained <- members$n_cells >= minimum
  members$reason <- ifelse(members$retained, "training", "small_stratum_not_merged")

  # 小层仍保存在 members 和原始聚合矩阵中；retained 仅标记训练资格。
  # sample 纯度可反映同一生物重复内多文库来源，并不强迫每个文库独立。
  stats <- do.call(
    rbind,
    lapply(colnames(out), function(id) {
      ii <- which(ids == id)
      data.frame(
        METACELL_ID = id,
        organ = metadata$organ[ii[1]],
        cell_type = metadata$cell_type[ii[1]],
        replicate = metadata$replicate[ii[1]],
        sample = paste(sort(unique(metadata$sample[ii])), collapse = ";"),
        CELL_COUNT = length(ii),
        nUMI = sum(out[, id]),
        nGene = sum(out[, id] > 0),
        retained = length(ii) >= minimum,
        source_purity = max(table(metadata$sample[ii])) / length(ii),
        replicate_purity = max(table(metadata$replicate[ii])) / length(ii),
        type_purity = max(table(metadata$cell_type[ii])) / length(ii),
        max_pca_radius = max(sqrt(rowSums(
          sweep(coords[ii, , drop = FALSE], 2, colMeans(coords[ii, , drop = FALSE]))^2
        )))
      )
    })
  )
  stopifnot(
    nrow(members) == ncol(counts),
    !anyDuplicated(members$cell_id),
    all(table(members$cell_id) == 1)
  )
  list(mat = out, members = members, metadata = stats)
}
