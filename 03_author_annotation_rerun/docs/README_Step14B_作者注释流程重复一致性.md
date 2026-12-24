# Step14B：作者注释流程的重复一致性检查

脚本：[Step14B_Check_replicate_consistency_author_annotations_v5.R](../scripts/Step14B_Check_replicate_consistency_author_annotations_v5.R)。读取新的作者注释流程结果，对全部8个器官分别检查两个重复。检查过程不修改输入对象或RDS。

## 输入和运行

输入：

```text
results/analysis_2026/step14_merge_replicates_author_arc_raw/annotated_list.rds
```

使用安装Seurat v5、ggplot2和patchwork的服务器R环境。上传脚本后运行：

```bash
Rscript /public/home/liuzhongpeng/rice_singlecell_atlas/rice_analysis_2026/author_obj_pipeline/scripts/Step14B_Check_replicate_consistency_author_annotations_v5.R
```

输出目录：

```text
results/analysis_2026/step14B_replicate_QC_author_arc_raw/
```

## 三个检查模块

1. **UMI和基因数分布**：以 `sample` 分组，绘制 `nCount_RNA`、`nFeature_RNA` 小提琴图，纵轴使用对数尺度。这些指标来自自己的RNA raw counts，SCT降维不会把它们改成SCT指标。
2. **整体表达相关性**：`AggregateExpression` 将同一重复的RNA counts按基因求和，得到两个pseudobulk列；分别除以各列总counts并乘一百万，得到CPM，再计算 `log2(CPM + 1)` 的Pearson相关系数。至少在一个重复中达到1 CPM的基因参与计算；这项选择只影响相关性计算，不删除Seurat对象中的基因。散点每个点代表一个基因，红线表示两个重复表达相等。
3. **作者细胞类型比例**：按 `sample + cell_type` 计数；某细胞类型比例为该类型细胞数除以当前重复全部细胞数，再乘100%。两个重复各自的比例总和为100%，未出现的类型计为0。并列条形图直接比较同一类型在两个重复中的占比。

Pearson计算会核对pseudobulk列名和样本名，兼容Seurat把下划线转换为短横线的情况，不仅依靠列顺序。

整体相关性反映两个重复的总体表达相似程度，不能单独证明所有细胞类型都一致。比例差异也需要结合样本采集、细胞数和Step14的UMAP及marker图判断，脚本不按固定阈值删细胞，也不执行差异表达检验。

## 输出文件

每个器官子目录中：

- `UMI_and_features_by_replicate.pdf`：两个重复的UMI和基因数分布。
- `pseudobulk_Pearson.pdf`：相关性散点图，标题标注器官、样本名和相关系数。
- `pseudobulk_logCPM_genes_used.csv`：参与Pearson计算的基因及两个重复的log2(CPM+1)，列名保留原样本名称。
- `cell_type_proportions.pdf`：两个重复的作者细胞类型比例比较。
- `cell_type_proportions.csv`：各类型细胞数量和百分比。

输出根目录中：

- `all_groups_UMI_and_features.pdf`：8器官UMI/基因数总览。
- `all_groups_pseudobulk_Pearson.pdf`：8器官Pearson总览。
- `all_groups_cell_type_proportions.pdf`：8器官细胞类型比例总览。
- `pseudobulk_Pearson_summary.csv`：各器官的样本名、细胞数、计算使用的基因数、CPM阈值和相关系数。
- `all_groups_cell_type_proportions.csv`：8器官的细胞类型数量和比例总表。
- `sessionInfo.txt`：R及包版本记录。

可以先查看三张总览，再查看有差异的器官单图和统计表。

确认重复情况后，可运行 [当前流程的Step19 hdWGCNA](README_Step19_ARC_raw与作者注释_hdWGCNA.md)，直接读取Step14的8器官列表。
