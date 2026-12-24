# Step14：合并重复、SCT降维和作者注释检查

脚本：[Step14_Merge_replicates_SCT_author_annotations_v5.R](../scripts/Step14_Merge_replicates_SCT_author_annotations_v5.R)。

## 输入和输出

输入为刚完成的raw版Step13列表：

```text
results/analysis_2026/step13_author_cells_arc_raw/annotated_list.rds
```

这个列表以16个重复样本命名，如 `Culm_Rep1`、`Culm_Rep2`。

输出目录：

```text
results/analysis_2026/step14_merge_replicates_author_arc_raw/
```

输出的 `annotated_list.rds` 以8个器官命名：Culm、Flag_Leaf、Leaf、Root、SAM、Tiller_Bud、SP、Spikelet。

## 处理逻辑

1. 提取同器官的Rep1、Rep2，合并RNA counts。Step13已经添加样本前缀，此处保留已有细胞名。
2. 记录并排除RNA总计数为0的细胞，防止SCT拟合时 `log(UMI)` 无法计算。Step13完整列表保留；不再追加基因数、UMI下限、MAD或双胞过滤。每个重复的输入、零计数排除数和输出数量写入 `cell_count_summary.csv`。
3. 在合并后的数据上运行 `NormalizeData`，生成RNA的 `data`，供表达展示和marker检查。
4. 从RNA counts运行SCTransform v2，创建SCT assay，使用3000个高变基因计算50个PC，以前30个PC建立邻居图和UMAP。
5. 保存0.1–0.5、间隔0.05的候选聚类，绘制0.1、0.2、0.3三套聚类及clustree。
6. 按作者 `cell_type` 和自己的 `sample` 绘图，检查作者注释与两个重复在新降维空间中的分布；存在作者marker文件时，额外绘制RNA DotPlot。

这是在每个器官内部重新建立PCA和UMAP空间。脚本未进行Harmony或IntegrateLayers批次整合。

## 注释与表达矩阵

- `cell_type`：从Step13继承的作者细胞类型；脚本结束时 `Idents(obj)` 也设为它。
- `author_*`：作者细胞ID、样本、组织、聚类和注释字段继续保留。
- `seurat_clusters`：本次计算的聚类编号；默认对应最后一套resolution。
- `SCT_snn_res.0.1` 等：本次不同resolution的聚类结果，均不替代作者 `cell_type`。
- RNA `counts`：自己的ARC raw计数。
- RNA `data`：合并后重新NormalizeData生成的表达。
- SCT：用于本次降维和聚类。SCT会有自己的基因筛选，RNA中仍保留合并后的基因集合，因此marker检查使用RNA。

## 图和文件

每个器官目录保存：

- `<器官>_annotated.rds`：合并后的已注释对象，带RNA、SCT、PCA、UMAP和候选聚类。
- `UMAP_author_annotations.pdf`：作者细胞类型。
- `UMAP_replicates.pdf`：两个重复分布。
- `UMAP_annotation_and_replicates.pdf`：以上两图并排展示。
- `UMAP_resolutions.pdf`：三套候选聚类。
- `clustree.pdf`：候选resolution之间的细胞流向。
- `DotPlot_author_markers.pdf`：按作者细胞类型展示RNA marker；marker文件存在且有可用基因时生成。
- `author_marker_expression.csv`：DotPlot计算的表达统计。
- `missing_RNA_markers.csv`：RNA中缺失的marker。
- `cell_type_counts_by_replicate.csv`：各细胞类型在两个重复中的数量。
- `zero_RNA_cells_excluded.csv`：RNA零计数细胞的ID和注释；没有时仅有表头。

输出根目录另存8器官 `annotated_list.rds`、16个重复的 `cell_count_summary.csv` 和 `sessionInfo.txt`。

## 运行和下游提取

需要安装Seurat v5、ggplot2、patchwork、clustree和future。上传后在服务器运行：

```bash
Rscript /public/home/liuzhongpeng/rice_singlecell_atlas/rice_analysis_2026/author_obj_pipeline/scripts/Step14_Merge_replicates_SCT_author_annotations_v5.R
```

作者marker默认路径为 `results/step15_author_markers/author_markers.rds`，来自Step15.1；未找到该文件时先完成降维并跳过DotPlot。

```r
ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"
group_list <- readRDS(file.path(
  ROOT,
  "results/analysis_2026/step14_merge_replicates_author_arc_raw/annotated_list.rds"
))
seob <- group_list[["Culm"]]
table(seob$cell_type)
DimPlot(seob, group.by = "cell_type", label = TRUE)
```

检查UMAP、marker表达和重复分布后，可提取相应器官及细胞类型做下游分析。

下一步运行 [Step14B重复一致性检查](README_Step14B_作者注释流程重复一致性.md)，进一步比较两个重复的UMI/基因数、整体表达相关性和细胞类型比例。
