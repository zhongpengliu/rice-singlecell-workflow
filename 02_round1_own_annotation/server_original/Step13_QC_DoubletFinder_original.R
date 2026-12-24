# ============================================================
# Step 13：Cell Ranger 原始输入 + Seurat QC + DoubletFinder（最终版）
# Step 13.1–13.14 顺序执行；每个 Step 内分别按样本并行
# 每个 future_lapply 是一个独立小循环，函数末尾的 s 是返回结果
# 不使用自定义并行函数；tryCatch 只为普通 R 错误加上步骤和样本名
# R 报错导致赋值未完成时，seob_list 仍保留本步骤开始前的对象
# 已经写入的图和 CSV 不会回滚；修复后重跑本步骤会覆盖它们
# 修复后重新运行该步骤即可；若要释放报错后的进程，运行 plan(sequential)
# 本脚本从原始矩阵重新分析，同名输出会覆盖；无需为换并行重跑已完成的数据
# ============================================================

library(dplyr)
library(ggplot2)
library(Seurat)
library(DoubletFinder)
library(clustree)
library(future)
library(future.apply)
library(parallelly)

# 关闭旧进程；新进程的 BLAS / OpenMP 计算限制为 1 线程
plan(sequential)
Sys.setenv(
  OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1", BLIS_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1", OMP_THREAD_LIMIT = "1"
)
set.seed(1)

# ============================================================
# 路径
# ============================================================

ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"
DATA_DIR <- file.path(ROOT, "results/cellranger_arc")
OUT_DIR <- file.path(ROOT, "results/step13_QC_DoubletFinder")
double_rate_file <- file.path(ROOT, "author_code/Single_cell_multiomics_in_rice/data/double_rate.txt")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

samples <- basename(list.dirs(DATA_DIR, recursive = FALSE))
# samples <- samples[1:2]
if (length(samples) == 0) stop("没有找到样本，请检查 DATA_DIR")

dcell.rate <- read.delim(double_rate_file) %>% arrange(cells)
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))


# ============================================================
# 并行配置：主要只需要调整下面两个数
# ============================================================

WORKERS <- 11L          # 普通步骤和 pANN 复用：最多同时处理 11 个样本
HEAVY_WORKERS <- 11L    # pK 扫描、首次 DoubletFinder、保存：并发上限 11

# 64 核、480 GB 的并发起点；实际内存仍取决于每个样本的细胞数
CORES <- min(64L, as.integer(parallelly::availableCores()))
WORKERS <- min(WORKERS, CORES, length(samples))
HEAVY_WORKERS <- min(HEAVY_WORKERS, WORKERS)

# 这是允许导出对象的大小上限，不代表申请或分配了 400 GB 内存
options(future.globals.maxSize = 400 * 1024^3)
PACKAGES <- c("Seurat", "DoubletFinder", "dplyr", "ggplot2", "clustree")

# 每一步开头明确设置所需并发；同样设置通常会复用进程
# workers = 1 时按样本顺序运行；控制台消息可能由 future 延后显示
# future.scheduling = Inf 表示每个样本一个任务，完成后再领取下一个

# ============================================================
# Step 13.1：构建 Seurat 对象（样本间并行）
# ============================================================

plan(multisession, workers = WORKERS)

cat("允许的核心数：", CORES, "| 当前 worker 数：", future::nbrOfWorkers(), "\n")

seob_list <- future_lapply(setNames(samples, samples), function(sample) {
  tryCatch({
    cat("\nStep 13.1 |", sample, "\n")
    x <- Read10X(file.path(DATA_DIR, sample, "outs/filtered_feature_bc_matrix"))
    # 列表中选择 RNA 表达矩阵；如果已经是单个矩阵，则直接使用
    if (is.list(x)) x <- x[["Gene Expression"]]
    if (is.null(x)) stop(paste(sample, "缺少 Gene Expression 矩阵"))

    # 提前按 Seurat 的规则把基因名中的下划线改成短横线
    gene_name_map <- data.frame(
      Input = rownames(x),
      Seurat = gsub("_", "-", rownames(x), fixed = TRUE)
    )
    if (anyDuplicated(gene_name_map$Seurat)) {
      stop("基因名转换后出现重名，请先检查原始名称，避免混淆不同基因")
    }
    rownames(x) <- gene_name_map$Seurat

    s <- CreateSeuratObject(x, project = sample, min.cells = 50, min.features = 200)
    s$samples <- sample
    # 保留读取时的名称对应关系，后续可用于匹配基因注释
    s@misc$gene_name_map <- gene_name_map
    s
  }, error = function(e) {
    stop(paste("Step 13.1 |", sample, "|", conditionMessage(e)), call. = FALSE)
  })
}, future.seed = 1, future.packages = PACKAGES, future.scheduling = Inf)

sapply(seob_list, dim)


# ============================================================
# Step 13.2：QC（样本间并行）
#
# 作者：nFeature > 200，nFeature < 8000，UMI cutoff
# 我们：保留 200-8000，同时用 MAD 代替 UMI cutoff
# 本步骤沿用所贴 Step 13 的 MAD 方案，未扫描作者的 0、1000……5000 UMI cutoff
# ============================================================

plan(multisession, workers = WORKERS)

seob_list <- future_lapply(seob_list, function(s) {
  sample <- as.character(s$samples[1])
  tryCatch({
    cat("\nStep 13.2 |", sample, "\n")

    dir.create(file.path(OUT_DIR, sample), recursive = TRUE, showWarnings = FALSE)

    ggsave(file.path(OUT_DIR, sample, "QC_before_violin.pdf"),
           VlnPlot(s, features = c("nFeature_RNA", "nCount_RNA"), layer = "counts", pt.size = 0), width = 8, height = 5)

    s <- subset(s, subset = nFeature_RNA > 200 & nFeature_RNA < 8000)

    m <- s@meta.data
    keep <- with(m, nCount_RNA >= median(nCount_RNA) - 3 * mad(nCount_RNA) &
                    nCount_RNA <= median(nCount_RNA) + 3 * mad(nCount_RNA) &
                    nFeature_RNA >= median(nFeature_RNA) - 3 * mad(nFeature_RNA) &
                    nFeature_RNA <= median(nFeature_RNA) + 3 * mad(nFeature_RNA))
    if (!any(keep)) stop(paste(sample, "QC 后没有保留细胞"))
    s <- subset(s, cells = rownames(m)[keep])
    if (ncol(s) <= 50) stop(paste(sample, "QC 后细胞数不足以运行 50 PCs"))

    ggsave(file.path(OUT_DIR, sample, "QC_after_violin.pdf"),
           VlnPlot(s, features = c("nFeature_RNA", "nCount_RNA"), layer = "counts", pt.size = 0), width = 8, height = 5)

    cat("Cells:", ncol(s), "\n")
    s
  }, error = function(e) {
    stop(paste("Step 13.2 |", sample, "|", conditionMessage(e)), call. = FALSE)
  })
}, future.seed = 1, future.packages = PACKAGES, future.scheduling = Inf)

sapply(seob_list, ncol)


# ============================================================
# Step 13.3：Normalize + HVG + PCA（样本间并行）
# ============================================================

plan(multisession, workers = WORKERS)

seob_list <- future_lapply(seob_list, function(s) {
  sample <- as.character(s$samples[1])
  tryCatch({
    cat("\nStep 13.3 |", sample, "\n")
    s <- NormalizeData(s)
    s <- FindVariableFeatures(s)
    s <- ScaleData(s)
    s <- RunPCA(s, npcs = 50)
    if (ncol(Embeddings(s, "pca")) < 50) stop(paste(sample, "实际 PCA 不足 50 维"))
    s
  }, error = function(e) {
    stop(paste("Step 13.3 |", sample, "|", conditionMessage(e)), call. = FALSE)
  })
}, future.seed = 1, future.packages = PACKAGES, future.scheduling = Inf)


# ============================================================
# Step 13.4：临时聚类（样本间并行）
#
# 只用于 modelHomotypic
# 不是最终 resolution
# ============================================================

plan(multisession, workers = WORKERS)

seob_list <- future_lapply(seob_list, function(s) {
  sample <- as.character(s$samples[1])
  tryCatch({
    cat("\nStep 13.4 |", sample, "\n")
    s <- FindNeighbors(s, dims = 1:30)
    s <- FindClusters(s, resolution = 0.5, random.seed = 1)
    print(table(s$seurat_clusters))
    s
  }, error = function(e) {
    stop(paste("Step 13.4 |", sample, "|", conditionMessage(e)), call. = FALSE)
  })
}, future.seed = 1, future.packages = PACKAGES, future.scheduling = Inf)


# ============================================================
# Step 13.5：扫描 pK，按最大 BCmetric 选候选值（样本间并行）
#
# 多个样本同时扫描；每个 paramSweep 内部使用 1 个核心，避免嵌套并行
# paramSweep() 内部已循环扫描 pN / pK；下面按最大 BCmetric 选择 pK
# ============================================================

plan(sequential)
gc()
plan(multisession, workers = HEAVY_WORKERS)

pk_results <- future_lapply(seob_list, function(s) {
  sample <- as.character(s$samples[1])
  tryCatch({
    cat("\nStep 13.5 |", sample, "\n")

    sweep <- paramSweep(s, PCs = 1:30, sct = FALSE, num.cores = 1)
    sweep.stats <- summarizeSweep(sweep, GT = FALSE)
    # 将 find.pK 生成的图保存到当前样本目录；发生错误也关闭 PDF
    pdf(file.path(OUT_DIR, sample, "pK_BCmetric.pdf"), width = 7, height = 5)
    bcmvn <- tryCatch(find.pK(sweep.stats), finally = dev.off())

    valid_pk <- bcmvn[is.finite(bcmvn$BCmetric), ]
    pK <- as.numeric(as.character(valid_pk$pK[which.max(valid_pk$BCmetric)]))
    if (length(pK) != 1 || !is.finite(pK) || pK <= 0) {
      stop(paste(sample, "没有找到有效的 pK，请检查参数扫描结果"))
    }

    # 可视化每个 pK 的 BCmetric，并在标题中标出最佳 pK
    p_pk <- ggplot(bcmvn, aes(x = pK, y = BCmetric)) +
      geom_col(fill = "#4DBBD5", width = 0.8) +
      labs(
        title = paste0(sample, " | pK parameter sweep"),
        subtitle = paste0("Best pK = ", pK),
        x = "pK",
        y = "BCmetric"
      ) +
      theme_classic() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))

    ggsave(
      file.path(OUT_DIR, sample, "pK_BCmetric_barplot.pdf"),
      p_pk, width = 8, height = 5
    )

    write.csv(bcmvn, file.path(OUT_DIR, sample, "pK_BCmetric.csv"), row.names = FALSE)
    cat("Best pK =", pK, "\n")

    rm(sweep, sweep.stats)
    gc()
    list(pK = pK, bcmvn = bcmvn)
  }, error = function(e) {
    stop(paste("Step 13.5 |", sample, "|", conditionMessage(e)), call. = FALSE)
  })
}, future.seed = 1, future.packages = PACKAGES, future.scheduling = Inf)

pk_list <- lapply(pk_results, `[[`, "pK")
bcmvn_list <- lapply(pk_results, `[[`, "bcmvn")

pk_list


# ============================================================
# Step 13.6：计算 nExp + homotypic 修正
# （计算量极小，保持普通 for 循环）
# ============================================================

df_param <- list()

for (sample in samples) {
  cat("\nStep 13.6 |", sample, "\n")
  s <- seob_list[[sample]]

  drate <- dcell.rate %>% filter(cells > ncol(s)) %>% slice(1) %>% pull(rate)
  # 沿用附件的 rate 表和 7.6% 回退值；需确认适合本次建库平台
  if (length(drate) == 0) drate <- 7.6
  if (length(drate) != 1 || !is.finite(drate) || drate <= 0 || drate >= 100) {
    stop(paste(sample, "doublet rate 无效"))
  }

  nExp <- round(ncol(s) * drate / 100)
  homotypic <- modelHomotypic(s$seurat_clusters)
  nExp.adj <- round(nExp * (1 - homotypic))
  if (nExp < 1 || nExp >= ncol(s) || !is.finite(nExp.adj) ||
      nExp.adj < 0 || nExp.adj > nExp) {
    stop(paste(sample, "nExp 或 homotypic 修正结果无效"))
  }

  df_param[[sample]] <- list(drate = drate, nExp = nExp, homotypic = homotypic, nExp.adj = nExp.adj)

  cat("Cells =", ncol(s), "\n")
  cat("Doublet rate =", drate, "%\n")
  cat("nExp =", nExp, "\n")
  cat("Homotypic =", homotypic, "\n")
  cat("Adjusted nExp =", nExp.adj, "\n")
}


# ============================================================
# Step 13.7：第一次 DoubletFinder（样本间并行）
#
# 使用未修正 nExp，生成 pANN
# ============================================================

# 按最大样本粗估内存；沿用最初脚本的估算，不能保证实际峰值
# 480 GB 中先按 70% 作为预算，并扣除主进程中的对象占用
object_gb <- sapply(seob_list, function(s) as.numeric(object.size(s)) / 1024^3)
distance_gb <- 8 * (sapply(seob_list, ncol) / 0.75)^2 / 1024^3
need_gb <- max(3 * distance_gb + 6 * object_gb + 2)
budget_gb <- 480 * 0.70 - 2 * sum(object_gb)
if (budget_gb < need_gb) stop("Step 13.7：单样本内存粗估超过预算")
DF_WORKERS <- min(HEAVY_WORKERS, as.integer(floor(budget_gb / need_gb)))
cat("第一次 DoubletFinder 实际并发：", DF_WORKERS, "\n")

plan(sequential)
gc()
plan(multisession, workers = DF_WORKERS)

seob_list <- future_lapply(seob_list, function(s) {
  sample <- as.character(s$samples[1])
  tryCatch({
    cat("\nStep 13.7 |", sample, "\n")

    s <- doubletFinder(s, PCs = 1:30, pN = 0.25, pK = pk_list[[sample]],
                       nExp = df_param[[sample]]$nExp, reuse.pANN = NULL, sct = FALSE)

    # 每个样本生成自己的 pANN 列；这里只检查是否计算成功
    pANN_name <- paste("pANN", 0.25, pk_list[[sample]], df_param[[sample]]$nExp, sep = "_")
    if (!pANN_name %in% colnames(s@meta.data)) stop("未生成预期 pANN 列：", pANN_name)
    cat("pANN:", pANN_name, "\n")
    s
  }, error = function(e) {
    stop(paste("Step 13.7 |", sample, "|", conditionMessage(e)), call. = FALSE)
  })
}, future.seed = 1, future.packages = PACKAGES, future.scheduling = Inf)


# ============================================================
# Step 13.8：第二次 DoubletFinder（样本间并行）
#
# 复用当前样本的 pANN，使用修正后的 nExp 调整分类阈值
# 不重算距离矩阵；最终分类统一保存为 s$doublet
# 单样本表在各自进程中保存，总表等全部样本完成后统一保存
# ============================================================

plan(sequential)
gc()
plan(multisession, workers = WORKERS)

seob_list <- future_lapply(seob_list, function(s) {
  sample <- as.character(s$samples[1])
  tryCatch({
    cat("\nStep 13.8 |", sample, "\n")

    p <- df_param[[sample]]
    # 上一步循环的局部变量不会传过来，因此在这里按当前样本生成列名
    pANN_name <- paste("pANN", 0.25, pk_list[[sample]], p$nExp, sep = "_")
    DF <- paste("DF.classifications", 0.25, pk_list[[sample]], p$nExp.adj, sep = "_")
    if (!pANN_name %in% colnames(s@meta.data)) {
      stop("缺少 pANN 列：", pANN_name, "；请先完成 Step 13.7")
    }

    # 复用的是当前样本第一次计算的列，不能使用其他样本的 pANN
    if (p$nExp.adj > 0) {
      s <- doubletFinder(s, PCs = 1:30, pN = 0.25, pK = pk_list[[sample]],
                         nExp = p$nExp.adj, reuse.pANN = pANN_name, sct = FALSE)
    } else {
      # 预期双胞为 0 时全部标记为 Singlet，避免向函数传入 nExp = 0
      s[[DF]] <- rep("Singlet", ncol(s))
    }

    # 固定两种类别，即使 Doublet 为 0，统计表也会保留这一行
    s$doublet <- factor(s[[DF, drop = TRUE]], levels = c("Singlet", "Doublet"))
    if (anyNA(s$doublet)) stop("双胞分类中出现缺失值或未知类别")

    counts <- table(s$doublet)
    sample_counts <- data.frame(Class = names(counts), Cells = as.integer(counts))
    print(sample_counts)
    write.csv(sample_counts, file.path(OUT_DIR, sample, "doublet.csv"), row.names = FALSE)
    ggsave(file.path(OUT_DIR, sample, "QC_doublet.pdf"),
           DimPlot(s, reduction = "pca", group.by = "doublet"), width = 6, height = 5)
    s
  }, error = function(e) {
    stop(paste("Step 13.8 |", sample, "|", conditionMessage(e)), call. = FALSE)
  })
}, future.seed = 1, future.packages = PACKAGES, future.scheduling = Inf)

# 必须在 Step 13.9 删除 Doublet 前统计；计算很轻，普通小循环即可
doublet_summary <- do.call(rbind, lapply(seob_list, function(s) {
  counts <- table(s$doublet)

  data.frame(
    Sample = as.character(s$samples[1]),
    Total = sum(counts),
    Singlet = as.integer(counts["Singlet"]),
    Doublet = as.integer(counts["Doublet"]),
    Doublet_percent = round(100 * counts["Doublet"] / sum(counts), 2),
    row.names = NULL
  )
}))

print(doublet_summary)
write.csv(
  doublet_summary,
  file.path(OUT_DIR, "all_samples_doublet_summary.csv"),
  row.names = FALSE
)


# ============================================================
# Step 13.9：删除 Doublet（样本间并行）
# ============================================================

plan(multisession, workers = WORKERS)

seob_list <- future_lapply(seob_list, function(s) {
  sample <- as.character(s$samples[1])
  tryCatch({
    cat("\nStep 13.9 |", sample, "\n")

    # 直接使用 Step 13.8 的最终分类；drop = TRUE 保留细胞名称
    DoubletFinder.class <- s[["doublet", drop = TRUE]]
    Singlets <- names(DoubletFinder.class[DoubletFinder.class == "Singlet"])
    s <- subset(s, cells = Singlets)

    if (ncol(s) <= 50) stop(paste(sample, "去双胞后细胞数不足以运行 50 PCs"))
    cat("Singlets =", ncol(s), "\n")
    s
  }, error = function(e) {
    stop(paste("Step 13.9 |", sample, "|", conditionMessage(e)), call. = FALSE)
  })
}, future.seed = 1, future.packages = PACKAGES, future.scheduling = Inf)

sapply(seob_list, ncol)


# ============================================================
# Step 13.10：去 Doublet 后重新标准化（样本间并行）
# ============================================================

plan(multisession, workers = WORKERS)

seob_list <- future_lapply(seob_list, function(s) {
  sample <- as.character(s$samples[1])
  tryCatch({
    cat("\nStep 13.10 |", sample, "\n")
    s <- NormalizeData(s)
    s <- FindVariableFeatures(s)
    s <- ScaleData(s)
    s <- RunPCA(s, npcs = 50)
    if (ncol(Embeddings(s, "pca")) < 50) stop(paste(sample, "实际 PCA 不足 50 维"))
    s <- RunUMAP(s, dims = 1:50, n.neighbors = 30, min.dist = 0.001, seed.use = 1)
    s <- FindNeighbors(s, dims = 1:50)
    s
  }, error = function(e) {
    stop(paste("Step 13.10 |", sample, "|", conditionMessage(e)), call. = FALSE)
  })
}, future.seed = 1, future.packages = PACKAGES, future.scheduling = Inf)


# ============================================================
# Step 13.11：循环测试 resolution（样本间并行）
#
# 与作者：
# 0.1 0.3 0.5 ... 1.9
# 这里保存各候选结果；最终 resolution 仍需结合 clustree 和 marker 选择
# ============================================================

plan(multisession, workers = WORKERS)

seob_list <- future_lapply(seob_list, function(s) {
  sample <- as.character(s$samples[1])
  tryCatch({
    cat("\nStep 13.11 |", sample, "\n")
    for (res in seq(0.1, 2, 0.2)) {
      s <- FindClusters(s, resolution = res, random.seed = 1)
    }
    s
  }, error = function(e) {
    stop(paste("Step 13.11 |", sample, "|", conditionMessage(e)), call. = FALSE)
  })
}, future.seed = 1, future.packages = PACKAGES, future.scheduling = Inf)

grep("RNA_snn_res", colnames(seob_list[[1]]@meta.data), value = TRUE)


# ============================================================
# Step 13.12：Clustree（样本间并行）
# ============================================================

plan(multisession, workers = WORKERS)

clustree_files <- future_lapply(seob_list, function(s) {
  sample <- as.character(s$samples[1])
  tryCatch({
    cat("\nStep 13.12 |", sample, "\n")

    p <- clustree(s, prefix = "RNA_snn_res.", node_label = "nFeature_RNA", node_label_aggr = "median") +
      guides(edge_colour = "none", edge_alpha = "none") +
      theme(legend.position = "bottom") +
      ggtitle(paste0(sample, " | cells: ", ncol(s)))

    ggsave(file.path(OUT_DIR, sample, "QC_clustree.pdf"), p, width = 7, height = 9)
    NULL
  }, error = function(e) {
    stop(paste("Step 13.12 |", sample, "|", conditionMessage(e)), call. = FALSE)
  })
}, future.seed = 1, future.packages = PACKAGES, future.scheduling = Inf)


# ============================================================
# Step 13.13：查看候选 resolution
# 这里只查看，不改变 Idents；默认身份仍对应上一步最后运行的 1.9
# ============================================================

# 查看图前关闭并行进程
plan(sequential)

sample <- samples[1]
s <- seob_list[[sample]]

print(DimPlot(s, group.by = "RNA_snn_res.0.5", label = TRUE))
print(DimPlot(s, group.by = "RNA_snn_res.0.7", label = TRUE))
print(DimPlot(s, group.by = "RNA_snn_res.0.9", label = TRUE))

table(s$RNA_snn_res.0.5)
table(s$RNA_snn_res.0.7)
table(s$RNA_snn_res.0.9)


# ============================================================
# Step 13.14：保存（每个样本并行保存，总列表串行保存）
# ============================================================

plan(multisession, workers = HEAVY_WORKERS)

rds_files <- future_lapply(seob_list, function(s) {
  sample <- as.character(s$samples[1])
  tryCatch({
    cat("\nStep 13.14 |", sample, "\n")
    output_file <- file.path(OUT_DIR, sample, paste0(sample, "_QC_DoubletFinder.rds"))
    saveRDS(s, output_file)
    output_file
  }, error = function(e) {
    stop(paste("Step 13.14 |", sample, "|", conditionMessage(e)), call. = FALSE)
  })
}, future.seed = 1, future.packages = PACKAGES, future.scheduling = Inf)

# 各样本保存完成后，关闭进程，再保存总列表
plan(sequential)

saveRDS(seob_list, file.path(OUT_DIR, "all_samples_QC_DoubletFinder.rds"))
saveRDS(list(pk_list = pk_list, bcmvn_list = bcmvn_list,
             df_param = df_param, doublet_summary = doublet_summary),
        file.path(OUT_DIR, "DoubletFinder_parameters.rds"))
cat("\nFinished:", OUT_DIR, "\n")
