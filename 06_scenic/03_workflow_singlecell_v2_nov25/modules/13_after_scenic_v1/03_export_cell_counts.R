# 输入：带器官名的 Seurat 列表、训练用 metacell loom、器官名。
# 输出：一个器官的原始细胞 RNA counts（HDF5 稀疏列矩阵）和可按 cell 对齐的 metadata。
suppressPackageStartupMessages(library(SeuratObject))
library(hdf5r)
args <- commandArgs(trailingOnly = TRUE)
source(file.path(Sys.getenv("SCENIC_PROJECT_ROOT"), "modules/config_utils.R"))
cfg <- read_workflow_config(args[1])
organ <- args[2]
stopifnot(organ %in% unlist(cfg$parameters$organ_order))
out <- file.path(cfg$outputs$cell_inputs, organ)
if (file.exists(out)) stop("输出目录已存在：", out)

s <- readRDS(cfg$inputs$seurat_rds)[[organ]]
if (is.null(s)) stop("Seurat 列表缺少器官：", organ)
if (!identical(as.character(Layers(s[["RNA"]], search = "^counts($|\\.)")), "counts"))
  stop("请使用与模块 06 相同、含单个 RNA counts 层的器官对象")
counts <- LayerData(s, assay = "RNA", layer = "counts")
loom <- H5File$new(cfg$inputs$metacell_loom, mode = "r")
genes <- as.character(loom[["row_attrs/Gene"]][])
loom$close_all()
stopifnot(!anyDuplicated(genes), all(genes %in% rownames(counts)), length(genes) > 0)
x <- as(counts[genes, , drop = FALSE], "dgCMatrix")
meta <- s[[]][colnames(x), , drop = FALSE]
fields <- cfg$parameters$metadata_columns
stopifnot(identical(rownames(meta), colnames(x)), all(unlist(fields) %in% names(meta)))
source(file.path(cfg$project_root,"modules/06_metacells/makeMetaCells.R"))
map<-read.delim(file.path(cfg$project_root,cfg$replicates$mapping),stringsAsFactors=FALSE)
bio<-map_biological_replicates(as.character(meta[[fields$sample]]),organ,map)
cells <- data.frame(cell = colnames(x), organ = organ, sample = meta[[fields$sample]],replicate=bio,
                    cell_type = meta[[fields$cell_type]], detected_genes = Matrix::colSums(x > 0))
if (!dir.create(out, recursive = TRUE)) stop("无法创建目录：", out)
h <- H5File$new(file.path(out, "counts_csc.h5"), mode = "w-")
# p 为每列的起止偏移，i 为非零元素的行号，x 为对应 counts，均按同一细胞顺序。
h[["p"]] <- x@p
h[["i"]] <- x@i
h[["x"]] <- x@x
h$close_all()
writeLines(genes, file.path(out, "genes.txt"))
write.table(cells, file.path(out, "cells.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
