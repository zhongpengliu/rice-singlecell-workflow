# ============================================================
# Step 15.2.1：手动定义 Culm cluster 与细胞类型的关系
# ============================================================

cluster2type <- c(
  "0" = "Procambium",
  "1" = "Low_Parenchyma cell",
  "2" = "Low_Procambium",
  "3" = "Vascular",
  "4" = "Epidermis",
  "5" = "Vascular",
  "6" = "Cortex",
  "7" = "Collenchyma",
  "8" = "Low_Vascular"
)

# ============================================================
# Step 15.2.2：检查是否所有 cluster 都已经注释
# ============================================================

clusters <- as.character(seob$seurat_clusters)

unmapped_clusters <- setdiff(
  unique(clusters),
  names(cluster2type)
)

if (length(unmapped_clusters) > 0) {
  stop(
    "以下 cluster 尚未注释：",
    paste(unmapped_clusters, collapse = ", ")
  )
}

# ============================================================
# Step 15.2.3：将注释写入 Seurat metadata
#
# unname() 删除 cluster2type 返回的 cluster 编号名称，
# 避免 Seurat 把 0、1、2……误认为细胞 barcode。
# ============================================================

cell_type <- unname(
  cluster2type[clusters]
)

names(cell_type) <- colnames(seob)

seob$cell_type <- cell_type

# 检查是否产生 NA
if (any(is.na(seob$cell_type))) {
  stop("cell_type 中出现 NA，请检查 cluster2type")
}

# 查看 cluster 与注释结果
table(
  cluster = seob$seurat_clusters,
  cell_type = seob$cell_type
)

# ============================================================
# Step 15.2.4：绘制注释后的 UMAP
# ============================================================

p4 <- DimPlot(
  seob,
  reduction = "umap",
  group.by = "cell_type",
  label = TRUE,
  repel = TRUE
) +
  ggtitle(
    paste0(
      sample,
      " | preliminary cell-type annotation"
    )
  )

p5 <- DimPlot(
  seob,
  reduction = "umap",
  group.by = "cell_type",
  split.by = "sample",
  label = TRUE,
  repel = TRUE
) +
  ggtitle(
    paste0(
      sample,
      " | annotation by replicate"
    )
  )

p_annotation <- p4 / p5 +
  plot_layout(heights = c(1, 1))

p_annotation

# ============================================================
# Step 15.2.5：整理 cluster 注释和细胞数量
# ============================================================

annotation_table <- as.data.frame(
  table(
    cluster = seob$seurat_clusters,
    cell_type = seob$cell_type
  )
)

# 删除组合表中细胞数量为 0 的行
annotation_table <- annotation_table[
  annotation_table$Freq > 0,
]

colnames(annotation_table)[3] <- "n_cells"

print(annotation_table)

# 查看每种细胞类型在 Rep1、Rep2 中的细胞数量
replicate_table <- as.data.frame(
  table(
    sample = seob$sample,
    cell_type = seob$cell_type
  )
)

replicate_table <- replicate_table[
  replicate_table$Freq > 0,
]

colnames(replicate_table)[3] <- "n_cells"

print(replicate_table)

# ============================================================
# Step 15.2.6：保存注释结果
# ============================================================

OUT_DIR <- file.path(
  ROOT,
  "results/step15_manual_annotation",
  sample
)

dir.create(
  OUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

ggsave(
  filename = file.path(
    OUT_DIR,
    paste0(sample, "_cell_type_annotation.pdf")
  ),
  plot = p_annotation,
  width = 16,
  height = 14,
  units = "in",
  limitsize = FALSE
)

write.csv(
  annotation_table,
  file = file.path(
    OUT_DIR,
    paste0(sample, "_cluster_annotation.csv")
  ),
  row.names = FALSE
)

write.csv(
  replicate_table,
  file = file.path(
    OUT_DIR,
    paste0(sample, "_cell_type_by_replicate.csv")
  ),
  row.names = FALSE
)

saveRDS(
  seob,
  file = file.path(
    OUT_DIR,
    paste0(sample, "_annotated.rds")
  )
)

cat(
  "\n注释完成：", sample,
  "\n结果目录：", OUT_DIR,
  "\n"
)