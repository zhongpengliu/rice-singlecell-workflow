# ============================================================
# Step 15：使用作者 marker 检查细胞类型，不重新寻找 marker
# 输入：Step 14 的组织/时期对象；作者 Supplementary Table 2。
# 先运行本脚本看图，再填写 cluster -> celltype，最后运行 Step15B。
# 本脚本不会自动把 marker 表中的细胞类型赋给你的 cluster。
# ============================================================

library(Seurat)
library(readxl)
library(ggplot2)
library(future)
library(future.apply)

ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"
INPUT_RDS <- file.path(ROOT, "results/step14_merge_replicates/all_tissues_resolution_candidates.rds")
MARKER_FILE <- file.path(
  ROOT, "table/2024-03-04957E-s3/Supplementary_Table_2.xlsx"
)
OUT_DIR <- file.path(ROOT, "results/step15_author_markers")
WORKERS <- 4L
options(future.globals.maxSize = 400 * 1024^3)
plan(sequential)

# ============================================================
# Step 15.1：读取对象和作者实际使用的 marker 表
# used 是作者用于注释的 marker；analyzed 是作者计算的差异基因结果。
# ============================================================

if (!file.exists(INPUT_RDS)) stop("找不到 Step 14 输出：", INPUT_RDS)
if (!file.exists(MARKER_FILE)) stop("找不到作者 marker 表：", MARKER_FILE)
alldata <- readRDS(INPUT_RDS)
markers <- as.data.frame(read_excel(
  MARKER_FILE, sheet = "Supplementary Table 2 (used)",
  range = "A2:D82", col_types = rep("text", 4)
))
names(markers) <- c("organ", "celltype", "gene", "reference")
markers[] <- lapply(markers, trimws)
if (anyNA(markers) || any(markers$gene == "")) stop("作者 marker 表存在空值，请核对")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# Step 15.2：选择对应的 marker 来源和待检查的聚类 resolution
# s3/s4/s6 是同一器官的不同发育时期，分别使用各时期 marker。
# SP 对应 Panicle SP8；Spikelet 对应 Seed。
# ============================================================

marker_source <- c(
  Culm = "Culm", Flag_Leaf = "Flag leaf", Leaf = "Leaf",
  Root = "Crown root", SAM = "Shoot apex", Tiller_Bud = "Tiller bud",
  Spikelet_s3 = "Panicle (SP3)", Spikelet_s4 = "Panicle (SP4)",
  Spikelet_s6 = "Panicle (SP6)", SP = "Panicle (SP8)",
  Spikelet = "Seed"
)

groups <- names(alldata)
missing_groups <- groups[is.na(marker_source[groups])]
if (length(missing_groups) > 0) {
  message("以下组尚未确定 marker 来源，本次暂不注释：", paste(missing_groups, collapse = ", "))
}
groups <- setdiff(groups, missing_groups)
if (length(groups) == 0) stop("没有可匹配 marker 的对象")

# 0.2 只是第一轮查看值。看完 Step 14 的 clustree 和本步 marker 图后，
# 可为每个组分别选择 0.1、0.15、0.2、0.25 或 0.3。
resolution <- setNames(rep(0.2, length(groups)), groups)
# resolution["Root"] <- 0.25

for (group in groups) {
  cat("\nStep 15.2 |", group, "\n")
  obj <- alldata[[group]]
  DefaultAssay(obj) <- "RNA"
  column <- paste0("RNA_snn_res.", resolution[[group]])
  if (!column %in% colnames(obj[[]])) stop(group, " 缺少聚类列：", column)
  if (inherits(obj[["RNA"]], "Assay5")) obj <- JoinLayers(obj, assay = "RNA")
  if (!"data" %in% Layers(obj[["RNA"]])) stop(group, " 缺少标准化 data，请先完成 Step 14")
  obj$annotation_cluster <- as.character(obj[[column, drop = TRUE]])
  Idents(obj) <- "annotation_cluster"
  obj@misc$annotation_resolution <- resolution[[group]]
  alldata[[group]] <- obj
  dir.create(file.path(OUT_DIR, group), recursive = TRUE, showWarnings = FALSE)
}

# ============================================================
# Step 15.3：按组并行绘制作者 marker 的 DotPlot 和 FeaturePlot
# 自动匹配原始 LOC_Os... 或 Seurat 中的 LOC-Os...；未找到的基因单独记录。
# 所有穗对象另画一张全时期 marker 图，辅助识别共同类型和其他发育状态。
# ============================================================

WORKERS <- min(WORKERS, length(groups), as.integer(parallelly::availableCores()))
plan(multisession, workers = WORKERS)

plot_files <- future_lapply(alldata[groups], function(obj) {
  group <- as.character(obj$analysis_group[1])
  tryCatch({
    cat("\nStep 15.3 |", group, "\n")
    group_dir <- file.path(OUT_DIR, group)
    res <- obj@misc$annotation_resolution
    source <- marker_source[[group]]
    is_panicle <- startsWith(source, "Panicle")
    m <- if (is_panicle) markers[startsWith(markers$organ, "Panicle"), ] else
      markers[markers$organ == source, ]
    if (nrow(m) == 0) stop("该 marker 来源没有匹配行：", source)
    
    m$feature <- m$gene
    absent <- !m$feature %in% rownames(obj[["RNA"]])
    m$feature[absent] <- gsub("_", "-", m$gene[absent], fixed = TRUE)
    m$found <- m$feature %in% rownames(obj[["RNA"]])
    write.csv(m, file.path(group_dir, "author_marker_match.csv"), row.names = FALSE)
    if (any(!m$found)) message(group, " 缺失 marker：", paste(unique(m$gene[!m$found]), collapse = ", "))
    
    selected <- if (source == "Panicle (all stages)") m else m[m$organ == source, ]
    genes <- unique(selected$feature[selected$found])
    if (length(genes) == 0) stop("本组的作者 marker 均未匹配，请核对基因 ID")
    labels <- setNames(vapply(genes, function(gene) {
      paste(unique(paste(selected$celltype[selected$feature == gene],
                         selected$gene[selected$feature == gene], sep = " | ")), collapse = "; ")
    }, character(1)), genes)
    
    p <- DotPlot(obj, features = genes, assay = "RNA", scale = FALSE,
                 cols = c("grey90", "red")) +
      scale_x_discrete(labels = labels) + RotatedAxis() + ggtitle(paste(group, "res", res))
    ggsave(file.path(group_dir, paste0("author_markers_res_", res, ".pdf")), p,
           width = max(8, length(genes) * 0.65), height = 8, limitsize = FALSE)
    ggsave(file.path(group_dir, paste0("UMAP_clusters_res_", res, ".pdf")),
           DimPlot(obj, label = TRUE), width = 8, height = 7)
    
    pdf(file.path(group_dir, paste0("FeaturePlot_res_", res, ".pdf")), width = 12, height = 6)
    tryCatch({
      for (gene in genes) {
        print(FeaturePlot(obj, features = gene, reduction = "umap", split.by = "sample",
                          order = TRUE, cols = c("grey90", "red")) +
                patchwork::plot_annotation(title = labels[[gene]]))
      }
    }, finally = dev.off())
    
    if (is_panicle) {
      p <- DotPlot(obj, features = unique(m$feature[m$found]), scale = FALSE,
                   cols = c("grey90", "red")) + RotatedAxis() + ggtitle(group)
      ggsave(file.path(group_dir, paste0("all_panicle_markers_res_", res, ".pdf")),
             p, width = 16, height = 7)
    }
    group_dir
  }, error = function(e) {
    stop(paste("Step 15.3 |", group, "|", conditionMessage(e)), call. = FALSE)
  })
}, future.seed = 1, future.packages = c("Seurat", "ggplot2"), future.scheduling = Inf)

# ============================================================
# Step 15.4：生成待填写的注释表，保存与该表对应的对象
# 看图后只填写 celltype 列；不确定的 cluster 可以写 Unknown。
# 不覆盖已经填写过的同一 resolution 注释表。
# ============================================================

plan(sequential)
for (group in groups) {
  cat("\nStep 15.4 |", group, "\n")
  obj <- alldata[[group]]
  res <- obj@misc$annotation_resolution
  counts <- table(obj$annotation_cluster)
  annotation <- data.frame(
    group = group, resolution = res, cluster = names(counts),
    cells = as.integer(counts), celltype = ""
  )
  group_dir <- file.path(OUT_DIR, group)
  annotation_file <- file.path(group_dir, paste0("cluster_annotations_res_", res, ".csv"))
  if (!file.exists(annotation_file)) write.csv(annotation, annotation_file, row.names = FALSE)
  saveRDS(obj, file.path(group_dir, paste0("annotation_input_res_", res, ".rds")))
}
saveRDS(resolution, file.path(OUT_DIR, "annotation_resolutions.rds"))
cat("\n请先查看作者 marker 表达图，填写各组的 cluster_annotations_res_*.csv，再运行 Step15B。\n")
