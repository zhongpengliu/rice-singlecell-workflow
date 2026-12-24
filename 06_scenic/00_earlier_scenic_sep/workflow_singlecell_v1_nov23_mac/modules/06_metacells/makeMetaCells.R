# ============================================================
# 功能：把一个 Seurat 对象中的相似细胞合并成 metacell
#
# 1. 在指定降维空间中寻找近邻并聚类
# 2. 同一聚类中的 RNA 原始 counts 相加
# 3. 只保留至少含 min.cells 个细胞的 metacell
# ============================================================

makeMetaCells <- function(
  seu,
  min.cells = 10,
  reduction = "pca",
  dims = 1:20,
  k.param = 15,
  resolution = 50,
  columns = list(sample = "sample", cell_type = "cell_type"),
  cores = 3
) {
  seu <- FindNeighbors(
    seu,
    reduction = reduction,
    dims = dims,
    k.param = k.param,
    verbose = FALSE
  )

  seu <- FindClusters(
    seu,
    resolution = resolution,
    verbose = FALSE
  )

  metadata <- seu[[]]
  metadata$METACELL_ID <- factor(metadata$seurat_clusters)
  if (!all(unlist(columns) %in% names(metadata))) stop("请核对 parameters.metadata_columns")
  count.layers <- Layers(seu[["RNA"]], search = "^counts($|\\.)")
  if (length(count.layers) != 1L || count.layers != "counts")
    stop("请先将此器官的 RNA counts 层合并为一个名为 counts 的层")
  counts <- LayerData(seu, assay = "RNA", layer = "counts")

  if (!setequal(rownames(metadata), colnames(counts))) stop("RNA counts 与 metadata 的细胞不一致")
  metacell.counts <- parallel::mclapply(
    levels(metadata$METACELL_ID),
    function(id) {
      cells <- rownames(metadata)[metadata$METACELL_ID == id]
      Matrix::rowSums(counts[, cells, drop = FALSE])
    },
    mc.cores = cores
  )

  metacell.counts <- do.call(cbind, metacell.counts)
  colnames(metacell.counts) <- levels(metadata$METACELL_ID)

  metacell.metadata <- as.data.frame(table(metadata$METACELL_ID))
  colnames(metacell.metadata) <- c("METACELL_ID", "CELL_COUNT")
  rownames(metacell.metadata) <- metacell.metadata$METACELL_ID

  kept <- as.character(
    metacell.metadata$METACELL_ID[metacell.metadata$CELL_COUNT >= min.cells]
  )

  if (!length(kept)) stop("该器官没有达到 min_cells 的 metacell：", seu@project.name)
  metacell.counts <- metacell.counts[, kept, drop = FALSE]
  metacell.metadata <- metacell.metadata[kept, , drop = FALSE]

  new.names <- paste0(seu@project.name, ".METACELL_", kept)
  colnames(metacell.counts) <- new.names
  rownames(metacell.metadata) <- new.names

  metacell.metadata$organ <- seu@project.name
  members <- data.frame(
    organ = seu@project.name, cell_id = rownames(metadata),
    sample = metadata[[columns$sample]], cell_type = metadata[[columns$cell_type]],
    metacell_id = paste0(seu@project.name, ".METACELL_", metadata$METACELL_ID),
    retained = metadata$METACELL_ID %in% kept
  )
  list(
    members = members,
    mat = metacell.counts,
    metadata = metacell.metadata
  )
}
