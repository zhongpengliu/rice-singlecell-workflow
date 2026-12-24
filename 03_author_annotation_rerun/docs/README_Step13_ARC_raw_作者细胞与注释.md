# Step13：ARC raw计数、作者细胞和作者注释

脚本：[Step13_Read_ARC_raw_with_author_annotations.R](../scripts/Step13_Read_ARC_raw_with_author_annotations.R)。此前filtered版保留，raw版结果另存。

## 第一部分：提取作者信息

读取 `zuozhe/GSE232863_scRNA_omics.Rds`，提取作者细胞ID、barcode、样本、组织、细胞类型和聚类编号。

- `cell_type` 和 `author_cell_type`：作者 `cluster_names` 的细胞类型名称。
- `author_cluster_id`：作者 `final_id2` 编号。
- `author_tissue`、`author_sample`、`author_cell_id`：作者的原始信息。
- `author_cluster`、`author_seurat_clusters`、`author_tissue_cluster`、`author_tissue_cluster_names`、`author_wsnn_res.0.1`：对象中存在时保留。
- `author_nCount_RNA` 和 `author_nFeature_RNA`：作者对象中的指标；新对象的同名无前缀指标由自己的raw计数重新计算。

作者完整metadata也保存为 `author_metadata.rds`。这里继承的是作者已完成的细胞类型注释，不是为每个细胞重新寻找marker。

## 第二部分：读取raw，匹配并添加注释

每个样本读取：

```text
results/cellranger_arc/<样本>/outs/raw_feature_bc_matrix.h5
```

只使用 `Gene Expression`。raw包含大量空液滴条形码，先按作者保留的细胞提取矩阵列，再建立Seurat对象。每个barcode只在对应样本内匹配；仅在两侧后缀不同且序列唯一时按16位序列匹配。

任一样本未匹配到全部作者细胞，脚本保存缺失名单并停止，不生成不完整的最终列表。raw是否达到100%需要在服务器运行后确认。全部匹配后，不再追加基因数、UMI、MAD或DoubletFinder细胞过滤；零RNA计数细胞保留并标记为 `zero_RNA_counts`，其数量写入匹配汇总。条形码匹配成功不等于RNA表达非零。

RNA的 `counts` 来自自己的ARC raw矩阵；`NormalizeData` 产生RNA的 `data`。作者表达矩阵、UMAP和聚类空间没有复制到新对象。

## 运行及结果

上传脚本后，在安装Seurat的服务器R环境运行：

```bash
Rscript /public/home/liuzhongpeng/rice_singlecell_atlas/rice_analysis_2026/author_obj_pipeline/scripts/Step13_Read_ARC_raw_with_author_annotations.R
```

输出目录：`/public/home/liuzhongpeng/rice_singlecell_atlas/results/analysis_2026/step13_author_cells_arc_raw/`。

- `author_metadata.rds`：完整作者metadata。
- `author_cell_annotations.csv/.rds`：作者细胞与注释对应表。
- `<样本>_author_cells_missing.csv`：未匹配作者细胞；成功时仅有表头。
- `<样本>_annotated.rds`：自己的raw表达计数加作者注释。
- `annotated_list.rds`：16个重复样本的最终对象列表。
- `retained_cell_annotations.csv`：最终细胞ID、输入/作者barcode、作者注释和新对象QC指标。
- `barcode_match_summary.csv`：每个样本匹配率和保留细胞的零RNA计数数量。

作者obj对应8个器官、16个重复样本，不包含额外的SP3、SP4、SP6时期。

```r
annotated_list <- readRDS(file.path(
  ROOT, "results/analysis_2026/step13_author_cells_arc_raw/annotated_list.rds"
))
seob <- annotated_list[["Culm_Rep1"]]
table(seob$cell_type)
head(seob[[]][, c("author_cell_id", "author_tissue", "cell_type")])
```
