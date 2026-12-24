# ============================================================
# Step 18：Leaf 与 Flag leaf 的 pseudobulk 差异表达分析
#
# 每次选择一种细胞类型：
# 1. 按 Rep1、Rep2 分别汇总原始 RNA counts
# 2. 使用 DESeq2 比较 Flag leaf 与 Leaf
# ============================================================

library(Seurat)
library(DESeq2)

ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"

annotated_list <- readRDS(file.path(
  ROOT,
  "results/step15_manual_annotation/annotated_list.rds"
))

OUT_DIR <- file.path(
  ROOT,
  "results/step18_Leaf_Flag_pseudobulk"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# Step 18.1：选择细胞类型
# ============================================================

CELL_TYPE <- "Mesophyll"

# ============================================================
# Step 18.2：提取并合并 Leaf 和 Flag leaf
# ============================================================

leaf <- annotated_list[["Leaf"]]
flag_leaf <- annotated_list[["Flag_Leaf"]]

leaf$tissue <- "Leaf"
flag_leaf$tissue <- "Flag_Leaf"

seob <- merge(
  leaf,
  y = flag_leaf,
  add.cell.ids = c("Leaf", "Flag_Leaf")
)

DefaultAssay(seob) <- "RNA"
seob <- JoinLayers(seob, assay = "RNA")

# 只保留本次需要比较的细胞类型。
seob <- subset(seob, subset = cell_type == CELL_TYPE)

# 查看四个生物学样本分别有多少个细胞。
print(table(seob$tissue, seob$sample))

# ============================================================
# Step 18.3：生成四个 pseudobulk 样本
#
# Leaf_Rep1、Leaf_Rep2、Flag_Leaf_Rep1、Flag_Leaf_Rep2
# 分别汇总，Rep1 和 Rep2 不会合并。
# ============================================================

pseudo <- AggregateExpression(
  seob,
  assays = "RNA",
  group.by = c("tissue", "sample"),
  return.seurat = TRUE,
  verbose = FALSE
)

print(pseudo[[]])

# ============================================================
# Step 18.4：DESeq2 差异表达分析
# ============================================================

Idents(pseudo) <- "tissue"

# AggregateExpression 会把分组名称中的下划线转换为短横线。
# 因此这里的实际身份是 "Flag-Leaf" 和 "Leaf"。
print(table(Idents(pseudo)))

de_result <- FindMarkers(
  pseudo,
  assay = "RNA",
  ident.1 = "Flag-Leaf",
  ident.2 = "Leaf",
  test.use = "DESeq2",
  min.cells.group = 2,
  verbose = FALSE
)

# avg_log2FC > 0：Flag leaf 表达更高。
# avg_log2FC < 0：Leaf 表达更高。
de_result$gene <- rownames(de_result)
de_result <- de_result[, c("gene", setdiff(colnames(de_result), "gene"))]

write.csv(
  de_result,
  file.path(
    OUT_DIR,
    paste0(CELL_TYPE, "_Flag_Leaf_vs_Leaf_pseudobulk_DESeq2.csv")
  ),
  row.names = FALSE
)

saveRDS(
  pseudo,
  file.path(OUT_DIR, paste0(CELL_TYPE, "_pseudobulk.rds"))
)

cat("\nFinished: ", OUT_DIR, "\n", sep = "")
