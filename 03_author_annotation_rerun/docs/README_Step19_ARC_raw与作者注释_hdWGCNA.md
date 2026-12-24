# Step19：ARC raw表达与作者注释的8器官hdWGCNA

脚本：[Step19_hdWGCNA_ARC_raw_author_annotations.R](../scripts/Step19_hdWGCNA_ARC_raw_author_annotations.R)。这是当前Step13、Step14、Step14B流程的后续分析，RNA表达来自你自己的ARC raw矩阵，细胞集合和 `cell_type` 继承作者注释。原有Step19脚本继续保留。

降维方案的区别和选择依据见：[Step19：两种降维方案的区别与选择](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/docs/Step19_两种降维方案的区别与选择.md)。

为什么本步骤使用RNA LogNormalize而不是SCTransform，见：[Step19：为什么使用RNA LogNormalize，而不是SCTransform](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/docs/Step19_为什么使用RNA_LogNormalize而不是SCTransform.md)。

## 输入和运行

输入为Step14合并后的8器官对象列表：

```text
results/analysis_2026/step14_merge_replicates_author_arc_raw/annotated_list.rds
```

Step14B用于检查这份列表的重复一致性，不生成另一份表达输入。

需要安装Seurat v5、hdWGCNA、WGCNA、ggplot2、patchwork和future。接口按[hdWGCNA官方教程](https://smorabit.github.io/hdWGCNA/articles/basic_tutorial.html)核对，实际使用的R和包版本会写入 `sessionInfo.txt`。

上传到服务器后运行：

```bash
Rscript /public/home/liuzhongpeng/rice_singlecell_atlas/rice_analysis_2026/author_obj_pipeline/scripts/Step19_hdWGCNA_ARC_raw_author_annotations.R
```

也可以在RStudio中打开脚本，按编号逐段运行。

结果保存到：

```text
results/analysis_2026/step19_hdwgcna_author_arc_raw/
```

## 按编号理解脚本

1. **路径和参数**：集中设置输入、输出、线程数、PCA、metacell和建网参数。默认WGCNA线程数为3，不能超过作业申请的CPU数。
2. **准备8器官RNA对象**：提取各器官的RNA counts及完整metadata，重新建立RNA对象；不追加QC过滤。已有器官PCA分别计算，因此重新建立8器官共同空间。
3. **共同降维**：NormalizeData、FindVariableFeatures、ScaleData、PCA、UMAP。PCA寻找相近细胞，UMAP用于展示，作者细胞类型保留。
4. **保存全部基因表达**：保存RNA counts和data，以及便于查看的“基因 × 器官”平均表达表。
5. **构建metacells**：候选基因需在至少一个器官的5%细胞中有表达；在同一 `tissue + sample` 内聚合25个相近细胞，两个metacells最多共享10个细胞。每个分组至少100个细胞。这里未按 `cell_type` 再细分分组，近邻由共同PCA确定。计数按成员细胞取平均，再用NormalizeMetacells生成RNA data。分组和参数含义见[官方metacell接口](https://smorabit.github.io/hdWGCNA/reference/MetacellsByGroups.html)。
6. **实际建网矩阵**：SetDatExpr使用8器官metacells的RNA data，形成“metacells × 基因”的datExpr，并排除零方差等不适合相关分析的候选基因，见[官方接口](https://smorabit.github.io/hdWGCNA/reference/SetDatExpr.html)。
7. **软阈值评估**：保存不同Power的拟合和连接度图。默认取Power至少3、R²至少0.8、斜率为负的最小Power，作为本次启发式选择；仍需查看图。没有满足条件的值时停止并提示人工选择。
8. **构建网络**：用bicor稳健相关构建signed网络，最小模块大小50，生成TOM和模块树。模块数量由数据决定。
9. **MEs和hMEs**：按照作者逻辑，从 `sample` 去掉重复编号得到 `group`；该列与 `tissue` 一致。先计算未经校正的MEs，再按 `group` 进行Harmony校正得到hMEs。两套矩阵均保存。
10. **两套kME和核心基因**：两个分支从同一套网络和初始模块开始，分别使用MEs与hMEs计算bicor kME；两者均沿用作者的非稀疏计算及重新分配逻辑，并分别提取每个模块前10个核心基因。
11. **统一名称并保存**：两套结果都命名为 `alldata-M1、alldata-M2……`，分别保存模块表、核心基因表、kME图和模块UMAP。最终Seurat对象默认保留作者式hMEs分支，并在 `dual_kME_results` 中额外保存两套表格。

PCA的3000个高变基因与建网基因集合是两回事；候选建网基因的5%条件和SetDatExpr筛选不会删除原对象中保存的RNA基因。

## MEs与Harmony的选择

本版按照作者代码运行 `ModuleEigengenes(group.by.vars = "group")`。`group` 由样本名去掉 `_Rep1/_Rep2` 得到，因此它与 `tissue` 相同。脚本保存未经校正的MEs和Harmony校正后的hMEs，并分别计算两套kME、hub genes和模块UMAP。

由于这里校正的 `group` 实际代表器官，Harmony可能同时削弱一部分真实器官差异。保留MEs和hMEs两套结果，是为了能够比较校正前后信号；使用结果时应在方法中明确说明这一点。

模块信号的计算在内部还会逐模块进行ScaleData和PCA；脚本在共同PCA前也已运行ScaleData，见[ModuleEigengenes源码](https://github.com/smorabit/hdWGCNA/blob/dev/R/ModuleEigengenes.R)。

这是跨8器官的全局网络，模块可能反映器官差异、细胞类型差异或细胞组成差异。若后续要研究某一细胞类型内部的共表达关系，需要另选该类型细胞建网。Metacells用于减少稀疏性，不是新增的独立生物学重复。

## 表达矩阵文件

所有矩阵位于 `expression_matrices/`。RDS保留矩阵的行列名称，可用readRDS读取。

- `single_cell_RNA_counts_all_genes.rds`：全部RNA基因 × 单细胞，自己的ARC原始计数。
- `single_cell_RNA_data_all_genes.rds`：全部RNA基因 × 单细胞，NormalizeData生成的log1p标准化表达。
- `all_genes_mean_normalized_by_tissue.csv`：全部RNA基因 × 器官。AverageExpression先还原非对数标准化表达，再按器官求细胞均值；不是pseudobulk求和计数。
- `metacell_RNA_counts_all_genes.rds`：全部RNA基因 × metacells，成员细胞counts平均值，可包含小数。
- `metacell_RNA_data_all_genes.rds`：全部RNA基因 × metacells，NormalizeMetacells得到的log1p标准化表达。
- `network_datExpr_metacells_by_genes.rds`：实际建网使用的metacells × 基因。与前面矩阵的方向相反，基因集合也经过选择。
- `module_eigengenes_MEs_cells_by_modules.rds/.csv`：单细胞 × 模块，未经Harmony校正的MEs。
- `module_eigengenes_hMEs_cells_by_modules.rds/.csv`：单细胞 × 模块，按照 `group` 校正的hMEs。

例如提取某基因的单细胞表达：

```r
expression <- readRDS(file.path(
  ROOT, "results/analysis_2026/step19_hdwgcna_author_arc_raw/expression_matrices/single_cell_RNA_data_all_genes.rds"
))
expression["LOC-Os01g74300", ]
```

## 对象、表和图片

输出根目录：

- `metacells.rds`：metacell对象，metadata中包含成员细胞信息。
- `eight_organs_before_network.rds`：软阈值评估后的建网前检查点。
- `eight_organs_after_network.rds`：建网后的检查点。
- `eight_organs_hdwgcna.rds`：最终对象，含RNA、共同PCA/UMAP、metacells和hdWGCNA结果。
- `TOM/`：网络拓扑重叠矩阵及计算缓存。
- `sessionInfo.txt`：软件版本记录。

`tables/`：

- `single_cell_metadata.csv`：自己的细胞名及作者细胞ID、样本、组织、细胞类型等字段。
- `metacell_metadata.csv`：metacell的器官、样本和成员细胞等信息。
- `all_genes_network_status.csv`：哪些基因通过5%条件，哪些实际参与建网。
- `network_gene_background.csv`：实际建网基因，供后续模块功能富集设置背景集合。
- `soft_power_table.csv`：软阈值评估结果。
- `module_genes_and_kME_MEs.csv`：基于未经校正MEs计算的模块归属和kME。
- `top10_hub_genes_MEs.csv`：每个非grey模块按MEs-kME选出的前10个核心基因。
- `module_genes_and_kME_hMEs.csv`：基于Harmony校正后hMEs计算的模块归属和kME。
- `top10_hub_genes_hMEs.csv`：每个非grey模块按hMEs-kME选出的前10个核心基因。
- `dual_kME_results_MEs_and_hMEs.rds`：两套模块表和核心基因表的合集。
- `mean_MEs_by_tissue.csv`：各器官未经Harmony校正的平均模块信号。
- `mean_hMEs_by_tissue.csv`：各器官Harmony校正后的平均模块信号。
- `analysis_parameters.rds`：本次输入路径和参数。

`plots/`：8器官共同UMAP、软阈值图、模块树，以及分别基于MEs和hMEs生成的kME图与模块信号UMAP。

grey表示未分配基因，不能作为一个生物学模块解释。若没有非grey模块，核心基因表为空，模块展示图不生成。

## 根据软阈值图继续建网

如果Step19.7未找到符合规则的Power，前面矩阵、软阈值图和建网前对象已保存。无需重做metacells。

保留脚本开头的library及Step19.1路径和参数设置，再读取检查点并填写自己选择的数值：

```r
alldata <- readRDS(file.path(OUT_DIR, "eight_organs_before_network.rds"))
author_reference <- alldata[[]][, c("author_cell_id", "cell_type"), drop = FALSE]
SOFT_POWER <- 9  # 示例；请根据自己的soft_power.pdf修改。
setwd(OUT_DIR)
```

然后从Step19.8运行到结束。`overwrite_tom = TRUE`允许重跑相同Power时更新本结果目录内的TOM。

本地检查了R语法和文档链接；完整建网需要在安装上述软件并具备输入数据的服务器执行。

完成Step19后运行pySCENIC的方法见：[Step23：按照论文方法运行pySCENIC](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/docs/README_Step23_pySCENIC.md)。

按组织、细胞类型和样本导出平均基因表达表，可运行：[Step19B_Export_average_gene_expression.R](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scripts/Step19B_Export_average_gene_expression.R)。

模块与表型关联、GO Slim/KEGG富集、作者marker定位和DME分析，可运行：[Step19C_hdWGCNA_downstream_analysis.R](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scripts/Step19C_hdWGCNA_downstream_analysis.R)。详细说明见：[README_Step19C_hdWGCNA下游分析.md](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/docs/README_Step19C_hdWGCNA下游分析.md)。
