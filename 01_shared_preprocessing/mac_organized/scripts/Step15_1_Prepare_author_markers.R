rm(list = ls())

# ============================================================
# Step 15.1：整理作者用于细胞类型注释的 marker
#
# 来源：Supplementary Table 2 (used)
# 输出：
# 1. author_markers_long.csv：方便人工查看和核对
# 2. author_markers.rds：供后续 DotPlot、FeaturePlot 和注释直接读取
# ============================================================

library(readxl)

ROOT <- Sys.getenv(
  "RICE_ATLAS_ROOT",
  unset = "/public/home/liuzhongpeng/rice_singlecell_atlas"
)
MARKER_FILE <- Sys.getenv(
  "AUTHOR_MARKER_FILE",
  unset = file.path(
    ROOT, "table/2024-03-04957E-s3/Supplementary_Table_2.xlsx"
  )
)
OUT_DIR <- Sys.getenv(
  "AUTHOR_MARKER_OUT_DIR",
  unset = file.path(ROOT, "results/step15_author_markers")
)

if (!file.exists(MARKER_FILE)) {
  stop("找不到作者 marker 表：", MARKER_FILE)
}
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)


# ============================================================
# 你的 11 个分析组与作者器官/时期名称的对应关系
# ============================================================

group_map <- c(
  Culm = "Culm",
  Flag_Leaf = "Flag leaf",
  Leaf = "Leaf",
  Root = "Crown root",
  SAM = "Shoot apex",
  Tiller_Bud = "Tiller bud",
  Spikelet_s3 = "Panicle (SP3)",
  Spikelet_s4 = "Panicle (SP4)",
  Spikelet_s6 = "Panicle (SP6)",
  SP = "Panicle (SP8)",
  Spikelet = "Seed"
)


# ============================================================
# 读取作者实际用于注释的 80 条 marker 记录
# ============================================================

marker_table <- as.data.frame(read_excel(
  MARKER_FILE,
  sheet = "Supplementary Table 2 (used)",
  range = "A2:D82",
  col_types = rep("text", 4)
))

names(marker_table) <- c(
  "author_organ", "celltype", "gene_author", "reference"
)

# 清理原表中的普通空格和不换行空格，但不改变原始基因 ID。
clean_text <- function(x) {
  trimws(gsub("\u00A0", " ", as.character(x), fixed = TRUE))
}
marker_table[] <- lapply(marker_table, clean_text)

if (nrow(marker_table) != 80L) {
  stop("作者 used 工作表应有 80 条 marker，实际读取：", nrow(marker_table))
}
if (anyNA(marker_table) || any(marker_table == "")) {
  stop("作者 marker 表中存在空值")
}
if (!setequal(unique(marker_table$author_organ), unname(group_map))) {
  stop("作者器官/时期名称与 group_map 不一致")
}

marker_table$analysis_group <- names(group_map)[
  match(marker_table$author_organ, unname(group_map))
]

# Seurat 会把 feature 名中的下划线转换成短横线，因此同时保存两种写法。
marker_table$gene_seurat <- gsub(
  "_", "-", marker_table$gene_author, fixed = TRUE
)

marker_table <- marker_table[, c(
  "analysis_group",
  "author_organ",
  "celltype",
  "gene_author",
  "gene_seurat",
  "reference"
)]


# ============================================================
# 按 analysis_group -> celltype 生成两层 marker 列表
#
# 示例：
# markers_by_group[["Root"]][["Meristem"]]
# ============================================================

markers_by_group <- setNames(
  lapply(names(group_map), function(group) {
    current_group <- marker_table[
      marker_table$analysis_group == group,
      ,
      drop = FALSE
    ]
    lapply(
      split(current_group$gene_seurat, current_group$celltype),
      unique
    )
  }),
  names(group_map)
)


# ============================================================
# 保存
# ============================================================

csv_file <- file.path(OUT_DIR, "author_markers_long.csv")
rds_file <- file.path(OUT_DIR, "author_markers.rds")

write.csv(
  marker_table,
  csv_file,
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

saveRDS(
  list(
    group_map = group_map,
    marker_table = marker_table,
    markers_by_group = markers_by_group
  ),
  rds_file
)

marker_summary <- data.frame(
  analysis_group = names(group_map),
  author_organ = unname(group_map),
  celltypes = vapply(markers_by_group, length, integer(1)),
  marker_records = vapply(names(group_map), function(group) {
    sum(marker_table$analysis_group == group)
  }, integer(1)),
  unique_genes = vapply(markers_by_group, function(x) {
    length(unique(unlist(x, use.names = FALSE)))
  }, integer(1)),
  row.names = NULL
)

print(marker_summary)
cat("\n作者 marker CSV：", csv_file, "\n")
cat("作者 marker RDS：", rds_file, "\n")

