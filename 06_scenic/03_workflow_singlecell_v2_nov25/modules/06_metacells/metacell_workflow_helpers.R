# 模块06的实际工作函数，由01_prepare_metacells.R调用；不是另一套独立流程。
# 参数与文件名沿用原实现。这里只提取边界清楚的步骤，不增加科学筛选规则。
# 主脚本负责执行顺序和随机种子；makeMetaCells.R继续负责核心分组及计数守恒。

# 1. 检查一个器官的RNA counts、基因顺序与已确认的重复/类型。
prepare_organ_rna_input <- function(s, organ, cfg, orig.genes = NULL) {
  if (is.null(s))
    stop("Missing organ: ", organ)

  layers <- as.character(Layers(s[["RNA"]]))
  layers <- layers[grepl("^counts($|[.])", layers)]
  if (!identical(layers, "counts"))
    stop("Single RNA counts layer required")

  DefaultAssay(s) <- "RNA"
  counts <- LayerData(s, assay = "RNA", layer = "counts")
  if (anyNA(counts@x) || any(counts@x < 0) || any(counts@x != floor(counts@x)))
    stop("Raw integer counts required")

  if (is.null(orig.genes))
    orig.genes <- rownames(counts)
  if (!setequal(orig.genes, rownames(counts)))
    stop("Gene sets differ")
  counts <- counts[orig.genes, , drop = FALSE]
  meta <- s[[]][colnames(counts), , drop = FALSE]
  cols <- cfg$parameters$metadata_columns
  for (f in unlist(cols))
    if (!f %in% names(meta))
      stop("Missing metadata: ", f)

  map <- read.delim(
    file.path(cfg$project_root, cfg$replicates$mapping),
    stringsAsFactors = FALSE
  )
  samples <- as.character(meta[[cols$sample]])
  bios <- map_biological_replicates(samples, organ, map)
  meta <- data.frame(
    organ = organ,
    cell_type = as.character(meta[[cols$cell_type]]),
    replicate = bios,
    sample = samples,
    row.names = colnames(counts)
  )
  if (any(!nzchar(meta$cell_type)) || anyNA(meta))
    stop("Missing cell type/group")
  list(object = s, counts = counts, metadata = meta, genes = orig.genes)
}

# 2. 按原顺序计算RNA几何；坐标只供近邻聚合，不是GRN表达。
calculate_rna_geometry <- function(s, counts, p) {
  s <- NormalizeData(
    s,
    assay = "RNA",
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = FALSE
  )
  s <- FindVariableFeatures(s, assay = "RNA", nfeatures = 2000, verbose = FALSE)
  s <- ScaleData(s, assay = "RNA", features = VariableFeatures(s), verbose = FALSE)

  dims <- as.integer(unlist(p$dims))
  if (!length(dims) || any(dims < 1) || anyDuplicated(dims))
    stop("Invalid PCA dims")
  npc <- min(max(dims), length(VariableFeatures(s)) - 1L, ncol(s) - 1L)
  if (npc < 2L || max(dims) > npc)
    stop("Insufficient RNA PCA dimension for configured dims")

  s <- RunPCA(
    s,
    assay = "RNA",
    features = VariableFeatures(s),
    npcs = npc,
    seed.use = p$seed,
    verbose = FALSE
  )
  coords <- Embeddings(s, "pca")[colnames(counts), dims, drop = FALSE]
  coords
}

# 在原核心结果上同步添加器官前缀，不改变分组或表达值。
prefix_metacell_ids <- function(mc, organ) {
  newids <- paste0(organ, ".", colnames(mc$mat))
  names(newids) <- colnames(mc$mat)
  mc$members$metacell_id <- unname(newids[mc$members$metacell_id])
  mc$metadata$METACELL_ID <- unname(newids[mc$metadata$METACELL_ID])
  colnames(mc$mat) <- newids
  mc
}

# 当前已选的局部表达保留规则；不是水稻物种强制要求。
retain_locally_expressed_genes <- function(detected, mc.cellmeta, p, keep) {
  tm <- mc.cellmeta
  key <- paste(tm$organ, tm$cell_type, sep = "::")
  for (g in unique(key)) {
    ii <- which(key == g)
    byrep <- sapply(
      unique(tm$replicate[ii]),
      function(r) rowSums(detected[, ii[tm$replicate[ii] == r], drop = FALSE]) > 0
    )
    if (is.null(dim(byrep)))
      byrep <- matrix(byrep, ncol = 1)
    keep <- keep | (
      rowSums(detected[, ii, drop = FALSE]) >= p$min_local_metacells &
        rowSums(byrep) >= p$min_local_replicates
    )
  }
  keep
}

# 主脚本先直接保存mc.mat；这里顺序保存成员和完整metadata，不改变旧输出。
save_metacell_metadata <- function(mc.members, mc.cellmeta, OUT) {
  write.table(
    mc.members, file.path(OUT, "00-1.mc.members.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  write.table(
    mc.cellmeta, file.path(OUT, "all_groups_metadata.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
}
