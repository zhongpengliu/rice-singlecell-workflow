## Aims:
## 水稻跨器官候选GRN与细胞类型活性；不是人类IFNB处理效应分析。
## Meta cell降低稀疏性并减少建网计算量，不恢复真实表达或判定零值真假。
## 准备pySCENIC输入：meta cell表达矩阵、TF list、rice rankings/annotation。

################### 00 Meta cell #######################
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(arrow)
  library(SCopeLoomR)
})
args <- commandArgs(trailingOnly = TRUE)
source(file.path(Sys.getenv("SCENIC_PROJECT_ROOT"), "modules/config_utils.R"))
cfg <- read_workflow_config(args[1])
source(file.path(cfg$project_root, "modules/06_metacells/makeMetaCells.R"))
source(file.path(cfg$project_root, "modules/06_metacells/metacell_workflow_helpers.R"))
p <- cfg$parameters$metacells
OUT <- cfg$outputs$metacells
if (file.exists(OUT))
  stop("Output exists")
dir.create(OUT, recursive = TRUE)

### 读入数据
## 本输入本来就是器官list；不照搬人类group的CTRL/STIM拆分。
## 保留正式workflow.py事务入口，不用setwd或任意source代替配置。
set.seed(p$seed)
seu.list <- readRDS(cfg$inputs$seurat_rds)

### 创建meta cell
## 方法选择（非物种必需）：RNA PCA邻域，organ×type×明确bio重复分层。
## 保持已选方法/参数，不为贴近案例而退回二维UMAP；核心函数在此直接调用。
metacells.list <- list()
orig.genes <- NULL
for (organ in unlist(cfg$parameters$organ_order)) {
  prepared <- prepare_organ_rna_input(seu.list[[organ]], organ, cfg, orig.genes)
  orig.genes <- prepared$genes
  coords <- calculate_rna_geometry(prepared$object, prepared$counts, p)
  mc <- makeMetaCells(
    counts = prepared$counts, metadata = prepared$metadata, coords = coords,
    target = p$target_cells, minimum = p$min_cells
  )
  metacells.list[[organ]] <- prefix_metacell_ids(mc, organ)
}

mc.mat <- do.call(cbind, lapply(metacells.list, function(mc) mc$mat))
mc.members <- do.call(rbind, lapply(metacells.list, function(mc) mc$members))
mc.members$cell_key <- paste(mc.members$organ, mc.members$cell_id, sep = "::")
if (anyDuplicated(mc.members$cell_key))
  stop("Duplicate organ-cell key")
mc.cellmeta <- do.call(rbind, lapply(metacells.list, function(mc) mc$metadata))
rownames(mc.cellmeta) <- mc.cellmeta$METACELL_ID
summary(mc.cellmeta$CELL_COUNT)

## 直观感受一下meta cell的好处
## 本轮不新增DimPlot/FeatureScatter：真实水稻对象尚未验证，不生成或编造图。

## 保存结果(meta cell matrix)
## 现有文件名/审计顺序保留；小组先完整保存，不能静默丢弃。
saveRDS(mc.mat, file.path(OUT, "00_all_groups_raw_counts.rds"))
save_metacell_metadata(mc.members, mc.cellmeta, OUT)

## 准备pySCENIC的输入文件
## (1) TF list文件
## 物种/参考替代：人类HGNC/hg38换为本工程MSU7/LOC-Os及rice参考。
## 方法选择：使用全候选TF目录并做表达筛选，不只取motif注释TF。
## 这里先指定来源；实际读取/写出放在过滤之后，以保留原来的I/O及失败顺序。
TF.file <- file.path(cfg$inputs$combined_reference, "all_candidate_TF_list.txt")

## (2) meta cell matrix (for step1): *.csv or *.loom
train <- mc.cellmeta$retained
if (sum(train) < 2L)
  stop("Insufficient training metacells")
mc.mat <- mc.mat[, mc.cellmeta$METACELL_ID[train], drop = FALSE]
mc.cellmeta <- mc.cellmeta[train, , drop = FALSE]

## (2.1) 过滤低表达基因
## 当前选择是原global/local双规则，不是照搬案例单一>=5，也不是物种强制。
detected <- mc.mat >= p$min_gene_count
expr.in.cells <- rowSums(detected)
genes.keep <- expr.in.cells >= p$min_detected_metacells
genes.keep <- retain_locally_expressed_genes(detected, mc.cellmeta, p, genes.keep)
full_library_depth <- colSums(mc.mat)
gene_filter_report <- data.frame(
  gene = rownames(mc.mat), n_metacells_detected = rowSums(detected),
  pass_expression_rule = genes.keep
)

## (2.2) 过滤不在cisTargetDB中的基因
## 仍按当前RNA基因顺序取交集，不改成案例的数据库列顺序。
cisdb <- read_feather(cfg$inputs$rankings)
genes.use <- intersect(rownames(mc.mat)[genes.keep], colnames(cisdb))
mc.mat <- mc.mat[genes.use, , drop = FALSE]
if (!nrow(mc.mat) || !ncol(mc.mat))
  stop("Empty training matrix")

## (1续) 按原ID/表达规则得到TFs；不改变实际写出顺序。
TFs.all <- readLines(TF.file)
TFs.all <- unique(TFs.all[grepl("^LOC-Os[0-9]{2}g[0-9]{5}$", TFs.all)])
TFs <- intersect(
  TFs.all, rownames(mc.mat)[rowSums(mc.mat >= p$min_gene_count) >= p$min_tf_detected_metacells]
)
if (!length(TFs))
  stop("No expressed verified-catalog TF")
gene_filter_report$in_rankings <- gene_filter_report$gene %in% colnames(cisdb)
gene_filter_report$keep <- gene_filter_report$gene %in% genes.use
gene_filter_report$is_candidate_TF <- gene_filter_report$gene %in% TFs.all
write.table(
  gene_filter_report, file.path(OUT, "gene_filter_audit.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)
writeLines(TFs, file.path(OUT, "Rice_expressed_TFs.txt"))
writeLines(genes.use, file.path(OUT, "training_genes.txt"))
write.csv(mc.cellmeta, file.path(OUT, "00-1.mc.metadata.csv"), row.names = TRUE)

## 保留当前raw主输入与logCP10k对照；不是新加的物种要求。
saveRDS(mc.mat, file.path(OUT, "00_training_raw_counts.rds"))
depth <- full_library_depth
if (any(depth <= 0))
  stop("Zero-depth training group")
saveRDS(
  log1p(sweep(mc.mat, 2, depth / 10000, "/")),
  file.path(OUT, "00_training_logCP10k_comparison_only.rds")
)

## 保存为loom文件
loom <- build_loom(
  file.name = file.path(OUT, "00-2.mc_mat_for_step1.loom"),
  dgem = mc.mat,
  default.embedding = NULL
)
loom$close()
writeLines(
  c(
    "geometry=explicit RNA LogNormalize/HVG/ScaleData/PCA; not expression input",
    "main_expression=raw_sum",
    "comparison_expression=log1p_CP10k; NOT passed to GRN"
  ),
  file.path(OUT, "METHOD.txt")
)

## 释放loom对象，允许其它进程占用loom文件
rm(loom)
gc()
