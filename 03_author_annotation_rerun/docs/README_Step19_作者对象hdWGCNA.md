> 文件已按流程归类。请先阅读 [分类总说明](../../README_分类说明.md)。本文中未带目录的脚本名，请到同流程的 `scripts/` 或 `legacy_scripts/` 查找；服务器输入和结果路径保持原样。

# Step 19：作者公开对象的 hdWGCNA 与完整 RNA 表达导出

脚本：`../scripts/Step19_hdWGCNA_Author_obj.R`。这是独立分析，输入为作者公开的 `GSE232863_scRNA_omics.Rds`，不读取你自己的 Step 13–15 结果。作者原脚本和已有的 Step19 脚本均保留。

## 运行

将脚本上传到 Linux 的 `rice_analysis_2026/author_obj_pipeline/scripts/`，在已安装 Seurat v5、Signac、hdWGCNA、WGCNA、Matrix、ggplot2、patchwork 的 R 环境运行。Signac 用于加载作者对象中 ChromatinAssay 的类定义；建网只使用 RNA。

```bash
Rscript /public/home/liuzhongpeng/rice_singlecell_atlas/rice_analysis_2026/author_obj_pipeline/scripts/Step19_hdWGCNA_Author_obj.R
```

也可在 RStudio 中按 Step 分段运行。`rm(list = ls())` 清空当前 R 环境中的变量。`THREADS <- 3` 不应超过当前作业申请的 CPU 数。脚本会将工作目录设为本次输出目录，以正确记录 hdWGCNA 的 TOM 路径。

输入：`/public/home/liuzhongpeng/rice_singlecell_atlas/zuozhe/GSE232863_scRNA_omics.Rds`。

输出：`/public/home/liuzhongpeng/rice_singlecell_atlas/results/analysis_2026/step19_hdwgcna_author_obj/`。再次运行会更新这个独立目录中的同名结果。

## 分析逻辑

1. 读取并更新对象的兼容结构，沿用作者已保存的 RNA counts、RNA data 和 PCA。没有重新进行 QC、去双胞、聚类或细胞注释。
2. 在建网前导出全部 RNA 基因表达及 metadata。你提供的对象打印结果为 37,960 个 RNA 基因、115,395 个细胞；实际保存数量以运行时对象为准。
3. 选择至少在一个器官中有 5% 细胞表达的基因。按 `tissue + sample` 分组，利用已有 PCA 前30维，将25个邻近细胞平均为一个 metacell，再进行 LogNormalize。
4. 使用8个器官的 metacell RNA data 建立全局共表达网络。保存 `SetDatExpr` 最终输出，包含适合建网的基因。
5. 评估 soft power，构建 signed/bicor 网络，识别模块，保存 TOM。
6. 计算单细胞模块特征值 MEs 和 Pearson kME，提取每个模块前10个核心基因。固定建网时的模块归属。
7. 对每个模块的所有成员基因保存表达矩阵，包括 grey 中未分配的基因。保存最终对象、参数和 PDF。

作者对象中 `tissue` 的原名为 `Root`（根）、`ST`（茎/Culm）、`leaf`（叶）、`Flag`（旗叶）、`SAM`（茎尖）、`Bud`（分蘖芽）、`SP`（SP8幼穗）、`Seed`（种子/Spikelet）。使用这些原名，不改写成你自己的组织名。公开对象只有8个主要器官，不能从中生成没有包含的 SP3、SP4、SP6 数据。

`k = 25` 指每个 metacell 聚合25个邻近细胞；`min_cells = 100` 指每个器官与样本组合至少需要100个细胞；`max_shared = 10` 限制构建时 metacells 的细胞重叠。最后一个参数不把 k 改成10。此处 `mode = "average"`，因此 metacell counts 存储平均计数，可能不是整数，不应用作 DESeq2 的原始样本计数。

## 保存哪些表达矩阵

`expression_matrices/` 中的大矩阵用 RDS 保存。它保留完整矩阵、行列名称和原有存储类型；RNA counts/data 的稀疏格式不改变表达值。没有把上亿个表达值展开为 CSV。

- `single_cell_counts_all_genes.rds`：全部 RNA 基因 × 全部单细胞，作者对象中保存的计数。
- `single_cell_data_all_genes.rds`：全部 RNA 基因 × 全部单细胞，作者保存的 log1p 标准化表达。已打印的标准化记录为 LogNormalize、scale.factor=10000。
- `single_cell_scale_data_existing.rds`：作者已有的 ScaleData 结果，存在时原样保存。通常仅有2000个高变基因，不能当作全部基因矩阵。
- `metacell_counts_all_genes.rds`：全部 RNA 基因 × 全部 metacells，本次聚合的平均计数。
- `metacell_data_all_genes.rds`：全部 RNA 基因 × 全部 metacells，本次 LogNormalize 后的表达。
- `network_datExpr_metacells_by_genes.rds`：metacells × 建网基因，`GetDatExpr(obj)` 的原样输出，也是网络实际输入。
- `network_data_genes_by_metacells.rds`：上一文件对应的转置方向，基因 × metacells，保持其基因、metacell 顺序。
- `all_genes_mean_normalized_by_tissue.csv`、`all_genes_mean_normalized_by_sample.csv`：全部基因按器官或重复求均值，便于直接查看。`AverageExpression(layer="data")` 先还原非对数标准化值，再求平均，因此它们不是平均 log 表达，也不是 pseudobulk 求和计数。
- `module_eigengenes_cells_by_modules.rds`、同名 CSV：细胞 × 模块的 MEs。ME 是模块表达的第一主成分，不是单个基因的表达量。

`module_expression/<模块名>_expression.rds` 是一个列表，内含四个矩阵：`single_cell_counts`、`single_cell_data`、`metacell_counts`、`metacell_data`。保存该模块的所有成员，不只保存前10个核心基因。模块名使用本次生成的颜色名；不要假设某个颜色一定存在。

“全部基因”指作者对象的 RNA assay 中仍然存在的全部基因。公开对象没有包含或此前已删除的基因无法凭 hdWGCNA 恢复。保存全部表达也不等于强制全部基因参与建网：低检出基因、无变异基因不适合计算网络相关性。

## 其他文件

- `tables/single_cell_metadata.csv`：所有细胞的 metadata，首列明确保存细胞名。
- `tables/metacell_metadata.csv`：metacell 名称、器官、重复，以及 hdWGCNA 保存的组成细胞信息。
- `tables/matrix_manifest.csv`：主要矩阵的文件名、维度和行列含义。
- `tables/all_genes_network_status.csv`：每个 RNA 基因是否被初选、是否实际建网、最终模块。未参与建网的模块为 NA；参与建网但未分配的模块为 grey。
- `tables/module_genes_and_kME.csv`：建网基因的模块归属和各模块 kME。
- `tables/top10_hub_genes.csv`：每个实际模块的前10个核心基因。
- `tables/soft_power_table.csv`、`plots/soft_power.pdf`：本次软阈值评估。
- `plots/module_dendrogram.pdf`：基因树和模块划分。
- `plots/module_kME_and_hubs.pdf`：kME 排名及核心基因。
- `plots/module_activity_UMAP.pdf`：在作者已有 UMAP 上展示 MEs。UMAP可能来自多组学处理；展示坐标不作为 RNA 网络的表达输入。
- `TOM/`：网络拓扑重叠结果，是基因关系数据，不能当作表达矩阵。
- `metacells.rds`：本次 metacell Seurat 对象。
- `author_before_network.rds`：软阈值评估完成后的检查点。
- `author_after_network.rds`：模块识别完成后的检查点。
- `author_8_organs_hdwgcna.rds`：最终对象，保留作者原有 assays、metadata、降维，以及新增 hdWGCNA 结果。
- `tables/analysis_parameters.rds`、`author_processing_commands.rds`、`sessionInfo.txt`：本次参数、作者对象中已有处理记录、实际软件版本。作者记录文件位于 tables 目录。

## 重新读取表达值

```r
library(Matrix)
ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"
OUT_DIR <- file.path(ROOT, "results/analysis_2026/step19_hdwgcna_author_obj")

# 全部单细胞标准化表达；行是基因，列是细胞。
expr <- readRDS(file.path(OUT_DIR, "expression_matrices/single_cell_data_all_genes.rds"))
dim(expr)
head(rownames(expr))
head(colnames(expr))

# 示例基因，使用作者矩阵中的真实编号。
gene <- "Os03g0122300"
gene_expression <- expr[gene, ]
head(gene_expression)

# 网络实际输入；方向是 metacells × 基因。
datExpr <- readRDS(file.path(OUT_DIR, "expression_matrices/network_datExpr_metacells_by_genes.rds"))
dim(datExpr)

# 选择一个已生成的模块文件，读取全部成员基因的标准化表达。
module_file <- list.files(file.path(OUT_DIR, "module_expression"), full.names = TRUE)[1]
module_expr <- readRDS(module_file)
names(module_expr)
dim(module_expr$single_cell_data)
```

## 参数选择与解释限制

`SOFT_POWER <- NULL` 自动寻找 Power≥3、拟合 R²≥0.8、拟合斜率为负的最小值。这是本脚本的启发式，不能证明这个值最优。若没有满足条件的值，脚本保存全部表达和建网前检查点后停止，查看软阈值图并手动选择；不要直接把作者的8或9认定为当前网络的最佳值。在 RStudio 可加载 `author_before_network.rds`，设置 `SOFT_POWER`，再从 `ConstructNetwork` 开始运行；需要后续保存矩阵时，应保留/重新读取前面步骤的矩阵变量。

这里建立8器官全局网络，默认不做模块 Harmony 校正，保存 MEs。作者公开对象的 sample 是器官内的重复，且每个 sample 对应一个器官；对这些 sample 直接校正可能同时削弱器官差异。已有 PCA 也原样沿用，未重新进行批次校正。网络可能同时反映器官、细胞类型、状态和技术因素，需要结合模块基因、重复表达和功能证据解释。

本次分组 metacells、按器官选择基因和不校正模块 MEs 是明确的分析选择，不能称为严格复现作者12脚本的模块。作者12脚本加载的 `alldata.Rdata` 也未证实与这个公开 RDS 完全相同。

保留作者的 RAP 基因编号，不自动转换成你的 LOC 编号。后续 GO/KEGG 富集需准备匹配的注释映射，并优先使用本次实际建网基因作为背景，不能混用不同编号。模块核心基因是相关性排序结果，不是已经验证的调控基因。

本地进行了 R 语法检查及矩阵导出的模拟验证；没有在 Linux 上运行115,395细胞的完整网络。接口参考 [hdWGCNA官方教程](https://smorabit.github.io/hdWGCNA/articles/basic_tutorial.html)、[按群体选择建网基因](https://smorabit.github.io/hdWGCNA/reference/SelectNetworkGenes.html)、[ModuleEigengenes](https://smorabit.github.io/hdWGCNA/reference/ModuleEigengenes.html)、[Seurat AverageExpression](https://satijalab.org/seurat/reference/averageexpression)。运行时版本由 sessionInfo 保存。
