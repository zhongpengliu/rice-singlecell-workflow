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
  counts <- LayerData(seu, assay = "RNA", layer = "counts")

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

  metacell.counts <- metacell.counts[, kept, drop = FALSE]
  metacell.metadata <- metacell.metadata[kept, , drop = FALSE]

  new.names <- paste0(seu@project.name, ".METACELL_", kept)
  colnames(metacell.counts) <- new.names
  rownames(metacell.metadata) <- new.names

  list(
    mat = metacell.counts,
    metadata = metacell.metadata
  )
}
