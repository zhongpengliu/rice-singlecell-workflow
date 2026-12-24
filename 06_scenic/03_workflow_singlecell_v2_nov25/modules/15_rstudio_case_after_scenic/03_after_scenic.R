################### After SCENIC #######################
## Aims:
## 从SCENIC outputs到水稻细胞类型的描述性生物学假设。
## 默认只看Flag_Leaf：哪些regulon在不同cell_type中呈现活性模式？
## 不照搬PBMC/CTRL/IFNB、不作细胞级处理差异p值或因果推断。
## 本脚本跟案例逐段读；这是独立R AUCell探索，不是13/14的统一Python评分。
## 在RStudio打开后先检查配置与包，再逐段运行；不要未经检查直接source整份。

## 运行前配置：换器官只换输入，不会删除其他器官。
project.dir <- "/public/home/liuzhongpeng/rice_singlecell_atlas_v1/workflow_singlecell_v2"
module.dir <- file.path(project.dir, "modules/15_rstudio_case_after_scenic")
input.rds <- file.path(project.dir, "inputs/expression/Flag_Leaf_annotated.rds")
regulon.file <- file.path(project.dir, "results/main_seed1/09_regulon_export/02_ctx.regulons.gmt")
list.element <- NULL               # 输入为总list时，必须显式指定真实元素名。
organ.column <- "organ"            # 若该列不存在，不能声称已核验器官标签。
organ.value <- NULL                # 多器官Seurat必须填真实organ值，不能拼各器官UMAP。
celltype.column <- "cell_type"     # 已知配置列名；真实RDS仍须运行时核对。
sample.column <- "sample"         # 只作样本描述，不将其当已确认生物重复/处理。
split.by <- NULL                   # 可填真实sample列；NULL最稳，不虚构group。
regulon.to.plot <- NULL            # 建议填09的原始唯一ID；NULL取首个非平凡可评分集合。
tf.to.plot <- NULL                 # 建议填RNA实际存在的TF基因ID；NULL尝试从集合ID提取。
allow.standalone.gmt <- FALSE      # 默认要求09的成功manifest与GMT/POLICY hash一致。
seed <- 1L                         # 本模块R随机种子，不等同Python跨实现复现保证。
min.size <- 10L                    # 与RNA背景求交后至少10成员；含TF自身若在集合中。
batch.size <- 500L
auc.fraction <- 0.05               # 在本次RNA全部基因背景中取排名前5%，normAUC=TRUE。
cores.requested <- 1L              # RStudio默认串行，避免fork交互会话；不是案例5核。
run.extra.umap <- FALSE
run.hvg.umap <- FALSE              # 只用现有RNA data/HVG；不自动归一化或重建HVG。
run.label <- format(Sys.time(), "Flag_Leaf_%Y%m%d_%H%M%S") # 换器官时同步改标签。

## 加载依赖（缺包就停，不自动安装/升级）。
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
source(file.path(module.dir, "R/case_io.R"))
required.packages <- c("Seurat", "SeuratObject", "tidyverse", "patchwork", "AUCell",
                       "clusterProfiler", "qs", "Matrix", "BiocParallel", "future",
                       "jsonlite", "digest", "uwot")
missing.packages <- required.packages[!vapply(required.packages, requireNamespace,
                                              logical(1), quietly = TRUE)]
if (length(missing.packages)) stop("缺少或无法加载R包：", paste(missing.packages, collapse = ", "))
library(Seurat)
library(tidyverse)
library(patchwork)
source(file.path(module.dir, "R/compute_module_score.R"))

allocated.cpus <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")))
if (is.na(allocated.cpus) || allocated.cpus < 1L) stop("SLURM CPU额度无效。")
if (length(cores.requested) != 1L || !is.finite(cores.requested) ||
    cores.requested < 1L || cores.requested != as.integer(cores.requested)) stop("cores.requested须为正整数。")
cores <- min(3L, allocated.cpus, cores.requested)
if (.Platform$OS.type == "windows") cores <- 1L
# Seurat/uwot可使用future worker数；本交互案例显式串行，AUCell内层也串行。
future::plan(future::sequential)
RNGkind("L'Ecuyer-CMRG")
set.seed(seed)
source.info <- check_gmt_source(regulon.file, allow.standalone.gmt)

## 导入Seurat对象
seu <- readRDS(input.rds)
if (!is.null(list.element)) {
  if (!is.list(seu) || !list.element %in% names(seu)) stop("list.element不存在。")
  seu <- seu[[list.element]]
}
if (!inherits(seu, "Seurat")) stop("输入不是Seurat；总list须明确指定list.element。")
if (!celltype.column %in% colnames(seu[[]])) stop("缺少cell_type元数据列。")
if (anyNA(seu[[]][[celltype.column]]) || any(!nzchar(as.character(seu[[]][[celltype.column]])))) {
  stop("cell_type有缺失/空标签；需先明确注释，不静默丢细胞。")
}
# 水稻替代：不移植人类双细胞/Eryth排除与人类celltype.levels。
if (organ.column %in% colnames(seu[[]])) {
  organ.labels <- unique(as.character(seu[[]][[organ.column]]))
  if (anyNA(organ.labels) || any(!nzchar(organ.labels))) stop("organ标签缺失。")
  if (length(organ.labels) > 1L && is.null(organ.value)) stop("多器官对象须明确organ.value。")
} else if (!is.null(organ.value)) {
  stop("要求筛选器官，但organ.column不存在。")
} else {
  message("未发现organ列：默认单器官仅据文件来源，未验证器官标签。")
}
if (!is.null(organ.value)) {
  cells.keep <- colnames(seu)[as.character(seu[[]][[organ.column]]) == organ.value]
  if (!length(cells.keep)) stop("所选organ无细胞。")
  seu <- subset(seu, cells = cells.keep)
}
if (!is.null(split.by) && (!split.by %in% colnames(seu[[]]) ||
    anyNA(seu[[]][[split.by]]))) stop("split.by必须是真实且无缺失的元数据列。")
if ("AUCell" %in% names(seu@assays) || any(c("umapRAS", "pcaRAS", "umapRAS2", "umapHVG") %in% Reductions(seu))) {
  stop("输入已有同名评分/降维；不覆盖，请使用原始注释对象。")
}
rna.counts <- read_rna_counts(seu, assay = "RNA")
has.original.umap <- "umap" %in% Reductions(seu)
if (has.original.umap) {
  print(DimPlot(seu, group.by = celltype.column, reduction = "umap", label = TRUE))
} else message("原umap不存在：显式跳过该段/对应FeaturePlot，不借用未知SCT PCA。")

## 导入regulon (gene list)
regulons <- clusterProfiler::read.gmt(regulon.file)
rg.names <- unique(regulons$term)
if (!length(rg.names) || anyNA(rg.names) || any(!nzchar(rg.names))) stop("GMT无有效唯一ID。")
regulon.list <- lapply(rg.names, function(rg) {
  unique(subset(regulons, term == rg)$gene)
})
names(regulon.list) <- rg.names     # 保留09唯一ID，不再sub TF(Ng)，不造碰撞。
if (any(lengths(regulon.list) < 1L) || anyNA(unlist(regulon.list)) || any(!nzchar(unlist(regulon.list)))) stop("GMT含空/NA成员。")
summary(sapply(regulon.list, length))
print(regulon.list[1])

# 相对案例的明确QC改动：先记录缺失，再与RNA背景求交，门槛作用于可测成员。
# 背景保留RNA counts全部基因（包括零表达行），不是只取regulon基因。
regulon.coverage <- data.frame(
  canonical_id = names(regulon.list), members_GMT = lengths(regulon.list),
  members_RNA = vapply(regulon.list, function(g) sum(g %in% rownames(rna.counts)), integer(1))
)
regulon.coverage$coverage <- with(regulon.coverage, members_RNA / members_GMT)
regulon.coverage$scored <- regulon.coverage$members_RNA >= min.size
regulon.list.scored <- lapply(regulon.list[regulon.coverage$scored], intersect, y = rownames(rna.counts))
if (!length(regulon.list.scored)) stop("没有集合在RNA中保留至少10成员；核对基因ID体系，不模糊重命名。")
if (any(regulon.coverage$coverage < 0.8)) warning("部分集合覆盖不足80%；见coverage表，不能当高置信结果。")
detected.genes <- Matrix::colSums(rna.counts > 0)
summary(detected.genes)
if (any(detected.genes < ceiling(auc.fraction * nrow(rna.counts)))) {
  warning("部分细胞检出基因少于aucMaxRank；尾部零值随机打平可能影响AUC，未自动过滤。")
}

out <- new_case_dir(project.dir, run.label)
source.info$input_rds <- normalizePath(input.rds, mustWork = TRUE)
source.info$input_rds_sha256 <- source_sha256(input.rds)
source.info$gmt <- normalizePath(regulon.file, mustWork = TRUE)
source.info$method <- "independent_R_AUCell_case_GMT_subset_NOT_stage13"
source.info$parameters <- list(seed = seed, RNGkind = RNGkind(), min.size = min.size,
                               batch.size = batch.size, cores = cores, auc.fraction = auc.fraction,
                               normAUC = TRUE, keepZeroesAsNA = FALSE,
                               background = "all_selected_RNA_counts_features_in_original_order")
source.info$selection <- list(list.element = list.element, organ.column = organ.column,
                              organ.value = organ.value, celltype.column = celltype.column,
                              sample.column = sample.column, split.by = split.by)
source.info$code_sha256 <- setNames(lapply(c("03_after_scenic.R", "R/compute_module_score.R", "R/case_io.R"),
                                         function(f) source_sha256(file.path(module.dir, f))),
                                    c("03_after_scenic.R", "R/compute_module_score.R", "R/case_io.R"))
source.info$package_versions <- setNames(lapply(required.packages, function(p) as.character(utils::packageVersion(p))), required.packages)
assert_new(file.path(out, c("METHOD_SOURCE.json", "regulon_coverage.tsv", "RNA_gene_universe.tsv",
                           "selected_cell_metadata.tsv", "03-1.rice.regulons.rds")))
jsonlite::write_json(source.info, file.path(out, "METHOD_SOURCE.json"), auto_unbox = TRUE, pretty = TRUE)
write.table(regulon.coverage, file.path(out, "regulon_coverage.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(gene = rownames(rna.counts)), file.path(out, "RNA_gene_universe.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(cell = colnames(seu), seu[[]], detected_genes = detected.genes, check.names = FALSE),
            file.path(out, "selected_cell_metadata.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
f.regulons <- file.path(out, "03-1.rice.regulons.rds")
assert_new(f.regulons)
saveRDS(regulon.list, f.regulons)    # 原始GMT集合保留；可评分子集另由coverage表精确界定。

## 用AUCell计算RAS matrix
## RAS = regulon activity score；只执行一次，不照抄Windows/Linux两遍。
seu <- ComputeModuleScore(seu, gene.sets = regulon.list.scored, min.size = min.size,
                          batch.size = batch.size, cores = cores, assay = "RNA",
                          auc.fraction = auc.fraction)
DefaultAssay(seu) <- "AUCell"
regulon.map <- seu@misc$rstudio_case_aucell_feature_map
ras.mat <- SeuratObject::GetAssayData(seu, assay = "AUCell", layer = "data")
# 此入口以已核查的Seurat5 API为准；RDS中的v4 Assay由上述helper兼容读取。
ras.sd <- apply(ras.mat, 1L, stats::sd)
ras.features <- rownames(ras.mat)[is.finite(ras.sd) & ras.sd > 0]
ras.canonical <- ras.mat
rownames(ras.canonical) <- regulon.map$canonical_id[match(rownames(ras.mat), regulon.map$assay_feature)]
f.scores <- file.path(out, "03-1.rice.R_AUCell_scores.rds")
assert_new(c(f.scores, file.path(out, "regulon_feature_map.tsv")))
saveRDS(ras.canonical, f.scores)
write.table(regulon.map, file.path(out, "regulon_feature_map.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (!length(ras.features)) stop("评分全平凡；保留已有分数/覆盖表，不伪造图或完成。")
if (is.null(regulon.to.plot)) {
  regulon.to.plot <- regulon.map$canonical_id[match(ras.features[1L], regulon.map$assay_feature)]
  message("展示首个非平凡regulon（不是最强驱动TF）：", regulon.to.plot)
}
regulon.feature <- regulon.map$assay_feature[match(regulon.to.plot, regulon.map$canonical_id)]
if (is.na(regulon.feature)) stop("regulon.to.plot不在可评分集合中。")
if (is.null(tf.to.plot)) tf.to.plot <- sub("\\([+-]\\)(_extended)?$", "", regulon.to.plot)

DefaultAssay(seu) <- "AUCell"
p1 <- if (has.original.umap) FeaturePlot(seu, features = regulon.feature,
                                        reduction = "umap", split.by = split.by) + ggtitle(regulon.to.plot) else NULL
print(VlnPlot(seu, group.by = celltype.column, features = regulon.feature,
              split.by = split.by, pt.size = 0) + ylab("R AUCell activity") + ggtitle(regulon.to.plot))
# RNA图只用明确存在的data层；缺层就跳过，不把counts悄悄当log表达、不自动NormalizeData。
rna.data.layers <- SeuratObject::Layers(seu[["RNA"]], search = "^data$")
has.rna.data <- length(rna.data.layers) == 1L
rna.data <- if (has.rna.data) SeuratObject::LayerData(seu[["RNA"]], layer = "data") else NULL
if (has.rna.data) {
  has.rna.data <- (is.matrix(rna.data) || inherits(rna.data, "dgCMatrix")) &&
    setequal(colnames(rna.data), colnames(seu))
}
if (has.rna.data && tf.to.plot %in% rownames(rna.data)) {
  if (any(!is.finite(rna.data[tf.to.plot, , drop = FALSE]))) stop("RNA TF图数据含NA/Inf。")
  DefaultAssay(seu) <- "RNA"
  if (has.original.umap) {
    p2 <- FeaturePlot(seu, features = tf.to.plot, reduction = "umap", split.by = split.by)
    print(p1 / p2)                 # 上AUCell、下RNA：assay在各自调用前已明确切换。
  }
  print(VlnPlot(seu, group.by = celltype.column, features = tf.to.plot, split.by = split.by, pt.size = 0.2))
} else {
  if (!is.null(p1)) print(p1)
  message("跳过RNA TF图：缺唯一data层或TF不在RNA中；可设置真实tf.to.plot。")
}

## 用RAS matrix计算UMAP
DefaultAssay(seu) <- "AUCell"
check_embedding_input(as.matrix(ras.mat[ras.features, , drop = FALSE]), "RAS UMAP")
n.neighbors <- min(30L, ncol(seu) - 1L)
seu <- RunUMAP(object = seu, features = ras.features, umap.method = "uwot",
               metric = "correlation", # 沿案例的探索选择，不声称水稻普遍最优。
               n.neighbors = n.neighbors, seed.use = seed,
               reduction.name = "umapRAS", reduction.key = "umapRAS_")

## 可视化：原UMAP与UMAP on RAS（不宣称原图一定来自harmony）
p3 <- DimPlot(seu, reduction = "umapRAS", group.by = celltype.column)
print(p3)
if (has.original.umap) {
  p1 <- DimPlot(seu, reduction = "umap", group.by = celltype.column)
  print(p1 + p3)
}
if (sample.column %in% colnames(seu[[]])) {
  p4 <- DimPlot(seu, reduction = "umapRAS", group.by = sample.column)
  print(p4)                        # sample仅是描述性标签，未核验为生物重复。
}
f.umap <- file.path(out, "03.umapRAS_cell_type.pdf")
assert_new(f.umap)
ggsave(f.umap, p3, width = 8, height = 6)

## 换一种方式：PCA
DefaultAssay(seu) <- "AUCell"
# 仅降维去掉零方差集合，评分矩阵仍保留全部可评分集合。
seu <- ScaleData(seu, features = ras.features)
npcs <- min(30L, length(ras.features) - 1L, ncol(seu) - 1L)
seu <- RunPCA(object = seu, features = ras.features, npcs = npcs,
              seed.use = seed, reduction.name = "pcaRAS", reduction.key = "pcaRAS_")
p3 <- DimPlot(seu, reduction = "pcaRAS", group.by = celltype.column)
print(p3)
if (sample.column %in% colnames(seu[[]])) {
  p4 <- DimPlot(seu, reduction = "pcaRAS", group.by = sample.column)
  print(p3 + p4)
}
# PC1/PC2含义由数据审查，不照搬案例“细胞类型/IFNB”结论。
print(VlnPlot(seu, group.by = celltype.column, features = "pcaRAS_1", split.by = split.by, pt.size = 0))
print(VlnPlot(seu, group.by = celltype.column, features = "pcaRAS_2", split.by = split.by, pt.size = 0))
f.pca <- file.path(out, "03.pcaRAS_cell_type.pdf")
assert_new(f.pca)
ggsave(f.pca, p3, width = 8, height = 6)

f.seu <- file.path(out, "03-2.rice.seurat.R_AUCell.qs")
assert_new(f.seu)
qs::qsave(seu, f.seu)               # 不覆盖输入RDS，不写13/14目录。

### UMAP可视化的探索（默认关闭；不会自动启动）
if (run.extra.umap) {
  DefaultAssay(seu) <- "AUCell"
  seu <- RunUMAP(object = seu, features = ras.features, n.neighbors = min(500L, ncol(seu) - 1L),
                 min.dist = 0.05, metric = "correlation", umap.method = "uwot", seed.use = seed,
                 reduction.name = "umapRAS2", reduction.key = "umapRAS2_")
  p1 <- DimPlot(seu, reduction = "umapRAS", group.by = celltype.column)
  p3 <- DimPlot(seu, reduction = "umapRAS2", group.by = celltype.column)
  print(p1 + p3)
}

### 用高可变基因计算UMAP（默认关闭；不能借SCT residual/PCA冒充RNA）
if (run.hvg.umap) {
  if (!has.rna.data) stop("RNA无唯一data层，不能运行RNA HVG对照。")
  DefaultAssay(seu) <- "RNA"
  hvg <- VariableFeatures(seu[["RNA"]])
  if (length(hvg) < 3L || !all(hvg %in% rownames(rna.data))) stop("缺有效现有RNA HVG；本案例不自动重选。")
  rna.hvg <- SeuratObject::LayerData(seu[["RNA"]], layer = "data", features = hvg)
  check_embedding_input(as.matrix(rna.hvg), "RNA HVG UMAP")
  seu <- RunUMAP(object = seu, features = hvg, n.neighbors = n.neighbors,
                 metric = "correlation", umap.method = "uwot", seed.use = seed,
                 reduction.name = "umapHVG", reduction.key = "umapHVG_")
  p1 <- DimPlot(seu, reduction = "umapHVG", group.by = celltype.column)
  p3 <- DimPlot(seu, reduction = "umapRAS", group.by = celltype.column)
  print(p1 + p3)
}

# 案例在可选探索前保存；可选降维另存，不悄悄覆盖上面的qs。
if (run.extra.umap || run.hvg.umap) {
  f.extra <- file.path(out, "03-3.rice.optional_embeddings.qs")
  assert_new(f.extra)
  qs::qsave(seu, f.extra)
}
if (!identical(source_sha256(regulon.file), source.info$gmt_sha256) ||
    !identical(source_sha256(input.rds), source.info$input_rds_sha256)) stop("运行期间输入变化；不标记完成。")
assert_new(c(file.path(out, "sessionInfo.txt"), file.path(out, "COMPLETED.txt")))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
writeLines("Independent interactive R case completed; NOT canonical workflow _SUCCESS.",
           file.path(out, "COMPLETED.txt"))
unlink(file.path(out, "INCOMPLETE.txt")) # 只移除此新run由本脚本创建的状态文本。
message("独立案例结果：", out, "；不可与13/14分数直接混合。")
