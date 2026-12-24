# ============================================================
# Step 23M.1：生成 pySCENIC 使用的水稻 metacell 表达矩阵
#
# 输入：Step14 保存的 8 个器官 Seurat 对象
# 输出：metacell counts、metadata 和 loom 文件
# ============================================================

rm(list = ls())

library(Seurat)
library(Matrix)
library(data.table)
library(arrow)
library(SCopeLoomR)

# 输入和参数统一读取 config.yaml；本脚本结束后不启动 GRN。
config.file <- commandArgs(trailingOnly = TRUE)[1]
source(file.path(dirname(config.file), "modules/config_utils.R"))
cfg <- read_workflow_config(config.file)
OUT <- cfg$outputs$metacells
if (file.exists(OUT)) stop("输出目录已存在，停止：", OUT)
if (!dir.create(OUT, recursive = TRUE)) stop("无法创建输出目录：", OUT)
source(file.path(cfg$project_root, "modules/06_metacells/makeMetaCells.R"))

# ============================================================
# 1. 读取 8 个器官对象
# ============================================================

seu.list <- readRDS(cfg$inputs$seurat_rds)

# ============================================================
# 2. 每个器官分别生成 metacell
# ============================================================

organs <- names(seu.list)
if (!length(organs) || anyNA(organs) || any(!nzchar(organs)) || anyDuplicated(organs))
  stop("输入必须是有唯一器官名的 Seurat 列表")
metacells.list <- lapply(seq_along(seu.list), function(ii) {
  seu <- seu.list[[ii]]
  seu@project.name <- names(seu.list)[ii]

  makeMetaCells(
    seu = seu,
    min.cells = cfg$parameters$metacells$min_cells,
    reduction = cfg$parameters$metacells$reduction,
    dims = unlist(cfg$parameters$metacells$dims),
    k.param = cfg$parameters$metacells$k,
    resolution = cfg$parameters$metacells$resolution,
    columns = cfg$parameters$metadata_columns,
    cores = cfg$parameters$metacells$cores
  )
})

names(metacells.list) <- names(seu.list)

# cbind 按位置拼接；先按基因名对齐。基因集合不一致时停止。
genes <- rownames(metacells.list[[1]]$mat)
matrices <- lapply(metacells.list, function(mc) {
  ids <- rownames(mc$mat)
  if (anyDuplicated(ids) || !setequal(ids, genes)) stop("器官间 RNA 基因集合不一致或基因名重复")
  mc$mat[genes, , drop = FALSE]
})
mc.mat <- do.call(cbind, matrices)
# 去除 list 名称，避免 rbind 再给 metadata 的行名添加器官前缀。
mc.cellmeta <- do.call(rbind, unname(lapply(metacells.list, `[[`, "metadata")))
members <- do.call(rbind, unname(lapply(metacells.list, `[[`, "members")))
stopifnot(!anyDuplicated(colnames(mc.mat)), identical(colnames(mc.mat), rownames(mc.cellmeta)))
sizes <- table(factor(members$metacell_id[members$retained], levels = colnames(mc.mat)))
stopifnot(identical(as.integer(sizes), as.integer(mc.cellmeta$CELL_COUNT)))
write.table(members, file.path(OUT, "00-1.mc.members.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

dim(mc.mat)
summary(mc.cellmeta$CELL_COUNT)

saveRDS(mc.mat, file.path(OUT, "00-1.mc.mat.rds"))
write.csv(
  mc.cellmeta,
  file.path(OUT, "00-1.mc.metadata.csv"),
  row.names = TRUE
)

# ============================================================
# 3. 准备 pySCENIC 输入基因和 TF 列表
# ============================================================

# 从 motif 注释表提取有 motif 支持的水稻 TF。
motif2tfs <- fread(file.path(cfg$inputs$combined_reference, "motif_annotations.tbl"))
TFs <- sort(unique(motif2tfs$gene_name))

# 基因至少在 5 个 metacell 中有表达。
expr.in.metacells <- rowSums(mc.mat > 0)
mc.mat <- mc.mat[expr.in.metacells >= cfg$parameters$metacells$min_detected_metacells, , drop = FALSE]

# 只保留 cisTarget 排名数据库中存在的基因。
cisdb <- read_feather(cfg$inputs$rankings)

genes.use <- intersect(colnames(cisdb), rownames(mc.mat))
mc.mat <- mc.mat[genes.use, , drop = FALSE]

# 只把当前 metacell 矩阵中有表达的 TF 交给 GRNBoost2。
TFs <- intersect(TFs, rownames(mc.mat))
writeLines(TFs, file.path(OUT, "Rice_motif_supported_TFs.txt"))

cat("过滤后基因数：", nrow(mc.mat), "\n")
cat("用于 GRNBoost2 的 TF：", length(TFs), "\n")

# ============================================================
# 4. 保存 pySCENIC 使用的 loom
# ============================================================

loom.file <- file.path(OUT, "00-2.mc_mat_for_step1.loom")


loom <- build_loom(
  file.name = loom.file,
  dgem = mc.mat,
  default.embedding = NULL
)

loom$close()
rm(loom)
gc()

cat("\n完成，结果保存在：", OUT, "\n")
