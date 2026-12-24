> 文件已按流程归类。请先阅读 [分类总说明](../../README_分类说明.md)。本文中未带目录的脚本名，请到同流程的 `scripts/` 或 `legacy_scripts/` 查找；服务器输入和结果路径保持原样。

# Step 13–15：QC、重复合并与细胞类型注释说明

本文档说明当前项目中 Step 13 到 Step 15 各脚本的用途、输入、输出，以及不同阶段应该使用哪个 Seurat 对象。文中路径均以 Linux 项目根目录为准：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas
```

## 一、整体技术路线

```mermaid
flowchart TD
    A[Cell Ranger ARC 输出] --> B1[Step 13 原始矩阵版本]
    A --> C[CellBender 去除环境 RNA]
    C --> B2[Step 13 CellBender 版本]
    B1 --> D[seob_list：22 个单样本 Singlet 对象]
    B2 --> D
    D --> E[Step 14：每个组织或时期合并 Rep1、Rep2]
    E --> F[group_list：11 个共同 RNA 聚类空间]
    F --> G[Step 14B：检查两个重复的一致性]
    F --> H[Step 15.1：整理作者 marker]
    H --> I[Step 15.2：选择 resolution 并写入手动注释]
    I --> J[annotated_list：11 个最终注释对象]
    J --> K[细胞比例、差异表达、pseudobulk 等下游分析]
```

三个最重要的对象是：

- `seob_list`：Step 13 的结果，包含 22 个分别完成 QC 和去双胞的单样本对象。
- `group_list`：Step 14 的结果，包含 11 个组织或时期对象；每个对象内含该组的 Rep1 和 Rep2。
- `annotated_list`：Step 15 的结果，包含 11 个已经写入 `cell_type` 的对象，是后续分析的主要入口。

这些都是“Seurat 对象的命名列表”。例如 `group_list[["Culm"]]` 是一个 Seurat 对象，整个 `group_list` 本身不是把 11 个组织合成的单一 Seurat 对象。

## 二、Step 13：单样本 QC 和去除双胞

### 1. `Step13_QC_DoubletFinder_original.R`

这是当前**未经过 CellBender**的正式 Step 13 脚本。

输入：

```text
results/cellranger_arc/<样本名>/outs/filtered_feature_bc_matrix/
```

主要工作：

1. 从每个 Cell Ranger ARC 样本读取 `Gene Expression` 矩阵并建立 Seurat 对象。
2. 保留 `200 < nFeature_RNA < 8000` 的细胞，再执行 UMI 和基因数的 MAD 筛选。
3. 在上述结果上继续要求 `nFeature_RNA >= 500` 且 `nCount_RNA >= 1000`。
4. 每个样本分别运行 `NormalizeData`、高变基因、`ScaleData` 和 PCA。这些结果只用于 DoubletFinder。
5. 用临时聚类结果计算 `modelHomotypic`，估计同型双胞比例。
6. 扫描 pK，并以最高 BCmetric 对应的 pK 作为该样本候选值。
7. 第一次 DoubletFinder 用未修正的 `nExp` 计算 pANN；第二次复用同一样本的 pANN，并使用同型双胞修正后的 `nExp.adj` 调整分类阈值。
8. 将最终分类统一写入 `doublet`，只保留 `Singlet`。
9. 删除临时标准化层、PCA、邻居图和临时聚类，只保留 RNA `counts` 和 metadata。这样可减小文件，也能防止把 Step 13 的临时聚类误当成正式聚类。

主要输出目录：

```text
results/step13_QC_DoubletFinder/
```

关键输出：

- `all_samples_QC_DoubletFinder.rds`：22 个单样本 Singlet 对象组成的 `seob_list`，供 Step 14 使用。
- `<样本名>/<样本名>_QC_DoubletFinder.rds`：单个样本的 Singlet 对象。
- `DoubletFinder_parameters.rds`：每个样本的 pK、BCmetric、双胞率、`nExp`、同型修正结果和双胞汇总。
- `all_samples_doublet_summary.csv`：所有样本的 Singlet、Doublet 数量和双胞比例。
- `<样本名>/doublet.csv`：该样本的 Singlet、Doublet 数量。
- `<样本名>/pK_BCmetric.csv`、`pK_BCmetric.pdf` 和 `pK_BCmetric_barplot.pdf`：pK 扫描结果。
- QC 小提琴图和 DoubletFinder PCA 图：用于检查过滤和双胞分类。

### 2. `Step13_QC_DoubletFinder_cellbender.R`

这是经过 CellBender 去除环境 RNA 后的 Step 13 版本。它和原始矩阵版本的 QC、pK 扫描、DoubletFinder、去双胞及保存逻辑相同，主要差别是输入文件和输出目录。

输入：

```text
results/cellbender_qc/<样本名>/outs/cellbender_output_filtered_seurat.h5
```

输出：

```text
results/step13_CellBender_QC_DoubletFinder/
```

两套 Step 13 是两条可比较的分析路线，应当**二选一作为某次 Step 14 的输入**，不能把二者依次运行在同一批对象上。当前 `Step14_Merge_replicates_by_tissue_parallel.R` 默认读取未经过 CellBender 的版本。如果以后要分析 CellBender 版本，只需把 Step 14 的 `INPUT_RDS` 改为：

```text
results/step13_CellBender_QC_DoubletFinder/all_samples_QC_DoubletFinder.rds
```

并建议同时换一个 Step 14 输出目录，防止覆盖原始矩阵路线的结果。

### 3. `Step13_doublet_summary_from_csv.R`

这是一个辅助汇总脚本：读取各样本的 `doublet.csv`，再生成总表 `all_samples_doublet_summary.csv`。

正式 Step 13 现在已经直接生成相同用途的总表，因此正常完整运行 Step 13 后不必再运行此脚本。该脚本仍使用旧根目录 `/public/.lzp-bak/rice_singlecell_atlas`；只有在需要从旧结果重新汇总时才使用，并先核对 `ROOT`。

### Step 13 完成后读取什么

未经过 CellBender的路线：

```r
ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"

seob_list <- readRDS(file.path(
  ROOT,
  "results/step13_QC_DoubletFinder/all_samples_QC_DoubletFinder.rds"
))
```

CellBender 路线：

```r
seob_list <- readRDS(file.path(
  ROOT,
  "results/step13_CellBender_QC_DoubletFinder/all_samples_QC_DoubletFinder.rds"
))
```

此时适合检查各样本剩余细胞数或重新汇总 QC。正式的共同聚类和注释应继续进入 Step 14。

## 三、Step 14：合并生物学重复并建立共同聚类空间

### 1. `Step14_Merge_replicates_by_tissue_parallel.R`

这是当前正式的 Step 14 脚本，适用于 Seurat v5。

输入：

```text
results/step13_QC_DoubletFinder/all_samples_QC_DoubletFinder.rds
```

它完成以下工作：

1. 读取 22 个单样本 Singlet 对象。
2. 根据样本名结尾的 `_Rep1` 和 `_Rep2` 建立 11 个组织或时期分组。
3. 向 metadata 写入：
   - `sample`：完整样本名，例如 `Culm_Rep1`。
   - `replicate`：`Rep1` 或 `Rep2`。
   - `analysis_group`：组织或时期，例如 `Culm`。
4. 用 `merge` 将同组的 Rep1、Rep2 细胞放入同一个 Seurat 对象。此操作不会把两个重复的 counts 相加。
5. 用 Seurat v5 的 `JoinLayers` 将合并产生的多个 RNA counts layer 合成共同的 `counts` layer。
6. 每个组织或时期从 counts 重新执行 `NormalizeData`、2000 个高变基因、`ScaleData` 和 PCA。
7. 基于前 30 个 PC 建立邻居图和 UMAP。
8. 对 `0.10、0.15、0.20、0.25、0.30` 五个 resolution 分别聚类，并把所有候选列保存在 metadata 中。
9. 生成 UMAP、PCA elbow 和 clustree，供人工选择合适的 resolution。

这里的“重新建立共同空间”就是：两个重复共同参与标准化、高变基因选择、PCA、邻居图、UMAP 和聚类。之后一个 cluster 可以同时包含 Rep1 和 Rep2 的细胞，但每个细胞原来的样本身份仍保存在 `sample` 中。

Step 13 已经做过一次标准化并不构成重复处理问题。Step 13 的标准化只服务于双胞识别，保存前已被清除；Step 14 合并后的细胞集合不同，因此需要从 counts 重新计算正式的分析空间。

主要输出目录：

```text
results/step14_merge_replicates/
```

关键输出：

- `all_tissues_resolution_candidates.rds`：11 个组织或时期对象组成的 `group_list`，是 Step 15 的主要输入。
- `<组织或时期>/<组织或时期>_resolution_candidates.rds`：单个分组对象。
- `sample_groups.csv`：22 个样本与 11 个分析组、Rep1/Rep2 的对应关系。
- `<组织或时期>/clustree.pdf`：不同 resolution 间 cluster 的分裂关系。
- `<组织或时期>/UMAP_by_sample.pdf`：检查两个重复在共同 UMAP 中的分布。
- `<组织或时期>/UMAP_res_*.pdf`：部分候选 resolution 的 UMAP。
- `<组织或时期>/PCA_elbow.pdf`：辅助检查使用的 PC 数量。

Step 14 当前生成 11 个独立的组织或时期图谱：`Culm`、`Flag_Leaf`、`Leaf`、`Root`、`SAM`、`Tiller_Bud`、`SP`、`Spikelet`、`Spikelet_s3`、`Spikelet_s4` 和 `Spikelet_s6`。它没有把 11 个组再合成一张全局图谱。

### 2. `Step14B_Check_replicate_consistency.R`

这是 Step 14 之后的只读质量检查，不修改 `group_list`，也不会覆盖 Step 14 对象。

它检查两件事：

1. 为每个组织或时期比较 Rep1、Rep2 的 `nCount_RNA` 和 `nFeature_RNA` 分布。
2. 按 `sample` 汇总原始 RNA counts，得到两个 pseudobulk；转换为 `log2(CPM + 1)` 后计算 Pearson 相关系数。相关性计算仅使用至少在一个重复中达到 1 CPM 的基因，这个筛选不会从 Seurat 对象删除基因。

输出目录：

```text
results/step14_replicate_QC/
```

关键输出：

- `all_groups_UMI_and_features.pdf`：11 个组的 UMI 和基因数总览。
- `all_groups_pseudobulk_Pearson.pdf`：11 个组的重复相关性总览。
- `pseudobulk_Pearson_summary.csv`：每组相关系数、细胞数和参与计算的基因数。
- 每个组目录中的单独小提琴图和 Pearson 散点图。

这一步建议在正式解释注释或差异表达前完成。如果某组的两个重复差异很大，应先检查样本质量、测序深度和批次来源，而不是仅凭 UMAP 强行注释。

### Step 14 完成后读取什么

```r
ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"

group_list <- readRDS(file.path(
  ROOT,
  "results/step14_merge_replicates/all_tissues_resolution_candidates.rds"
))

names(group_list)
seob <- group_list[["Culm"]]
```

此时对象已经具有正式 RNA 标准化结果、PCA、UMAP、邻居图，以及多个 `RNA_snn_res.*` 候选聚类列，适合开始 marker 注释。

## 四、Step 15：使用作者 marker 完成手动注释

### 1. `Step15_1_Prepare_author_markers.R`

这是 marker 整理脚本，不对 Seurat 对象进行注释。

输入：

```text
table/2024-03-04957E-s3/Supplementary_Table_2.xlsx
```

脚本读取工作表 `Supplementary Table 2 (used)` 中作者实际使用的 80 条 marker 记录，并完成：

- 将作者的器官名称映射到本项目的 11 个 `analysis_group`。
- 保留作者原始基因 ID、参考文献和细胞类型。
- 将基因名中的下划线转换为 Seurat 对象使用的短横线。
- 生成 `analysis_group -> celltype -> marker` 的两层列表，供 DotPlot 和注释脚本直接读取。

输出目录：

```text
results/step15_author_markers/
```

关键输出：

- `author_markers_long.csv`：便于人工查看和核对的长表。
- `author_markers.rds`：供 Step 15.2 读取的 marker 列表。

作者 marker 是注释证据，不等于自动得到正确细胞类型。最终仍需结合 DotPlot、UMAP、cluster 大小、重复间一致性和已知生物学进行人工判断。

### 2. `Step15_Author_marker_plots.R`

这是当前正式的 Step 15.2 脚本。11 个组的 resolution 和 `cluster -> cell_type` 映射已经写在脚本开头，脚本会循环全部组并保存最终结果。

当前采用的 resolution：

- `Culm = 0.15`
- `Flag_Leaf = 0.15`
- `Leaf = 0.15`
- `Root = 0.15`
- `SAM = 0.20`
- `Tiller_Bud = 0.20`
- `SP = 0.25`
- `Spikelet = 0.15`
- `Spikelet_s3 = 0.20`
- `Spikelet_s4 = 0.20`
- `Spikelet_s6 = 0.10`

主要工作：

1. 从 `group_list` 中依次提取 11 个对象。
2. 选择对应 resolution 的 `RNA_snn_res.*` 列，并将它设为本次的 `seurat_clusters`。
3. 读取该组对应的作者 marker，生成 cluster UMAP、DotPlot 和 marker 对照表。
4. 检查当前对象中的 cluster 是否全部存在于手工映射中，避免漏标或多标。
5. 将映射结果按细胞名对齐后写入 `cell_type`，并记录 `annotation_resolution`。
6. 生成按细胞类型着色的 UMAP，以及按 Rep1、Rep2 分开的细胞类型 UMAP。
7. 将 p1 到 p5、cluster 细胞数量和 marker 表合并到同一个 PDF。
8. 保存每组对象、每组注释表、重复细胞数量，以及全部 11 组的最终列表和汇总表。

`Low_` 前缀表示当前作者 marker 证据不足或具有歧义，例如 `Low_Vascular`、`Low_Unresolved`。这些标签可以保留在探索性分析中，但正式结论和差异表达前应优先复核；不要把 `Low_` 当成与高置信度标签完全等价的证据。

输入：

```text
results/step14_merge_replicates/all_tissues_resolution_candidates.rds
results/step15_author_markers/author_markers.rds
```

输出目录：

```text
results/step15_manual_annotation/
```

关键输出：

- `annotated_list.rds`：包含全部 11 个最终注释对象，是后续分析的主要输入。
- `all_cluster_annotations.csv`：所有组的 resolution、cluster、细胞类型和细胞数。
- `all_cell_type_by_replicate.csv`：各组内 Rep1、Rep2 的细胞类型数量。
- `annotation_progress.csv`：11 个组的完成状态和总细胞数。
- `<组织或时期>/<组织或时期>_annotated.rds`：单组最终对象。
- `<组织或时期>/<组织或时期>_p1_to_p5_annotation.pdf`：该组的完整注释证据图。
- 每组的 cluster 注释表和按重复统计的细胞类型表。

### 3. `Step15B_Apply_celltype_labels.R`

这是较早的“两阶段手动填 CSV，再把标签写回对象”的备用脚本。它依赖以下旧流程文件：

```text
annotation_resolutions.rds
annotation_input_res_*.rds
cluster_annotations_res_*.csv
```

当前正式的 `Step15_Author_marker_plots.R` 已经在同一个循环中检查映射、写入 `cell_type` 并生成 `annotated_list.rds`，因此完成当前 Step 15.2 后**不需要再运行 Step15B**。保留该文件仅用于回顾旧工作流；除非重新启用配套的 CSV 填写流程，否则它不能替代当前正式脚本。

### Step 15 完成后读取什么

```r
ROOT <- "/public/home/liuzhongpeng/rice_singlecell_atlas"

annotated_list <- readRDS(file.path(
  ROOT,
  "results/step15_manual_annotation/annotated_list.rds"
))

names(annotated_list)
seob <- annotated_list[["Culm"]]
table(seob$sample, seob$cell_type)
```

后续进行细胞比例、细胞类型内表达比较、差异表达或轨迹分析时，优先从 `annotated_list` 提取相应组织或时期对象。

## 五、推荐运行顺序

第一次完整运行：

```text
Step13_QC_DoubletFinder_original.R
    或 Step13_QC_DoubletFinder_cellbender.R
                    ↓
Step14_Merge_replicates_by_tissue_parallel.R
                    ↓
Step14B_Check_replicate_consistency.R
                    ↓
Step15_1_Prepare_author_markers.R
                    ↓
Step15_Author_marker_plots.R
```

其中：

- Step 13 两个版本只能选择一条输入路线。
- Step 14B 是质量检查，不会改变对象；它可以在 Step 15.1 前后运行，但应在正式解释注释或差异表达前查看。
- 如果作者的 Supplementary Table 2 没有变化，Step 15.1 通常只需运行一次。
- 修改某组 resolution 或 `cluster2type_by_group` 后，只需重新运行 Step 15.2，不必重新运行 Step 13 和 Step 14。
- 如果改变了 Step 13 的细胞过滤、DoubletFinder 结果或输入路线，则 Step 14 和 Step 15 都应重新运行，因为细胞集合已经改变。

## 六、缓存清除后应该读取哪个对象

根据想继续的阶段选择：

- 想重新合并重复或重做聚类：读取 Step 13 的 `all_samples_QC_DoubletFinder.rds`，对象名使用 `seob_list`。
- 想重新选择 resolution、查看 DotPlot 或修改注释：读取 Step 14 的 `all_tissues_resolution_candidates.rds`，对象名使用 `group_list`。
- 想做注释后的下游分析：读取 Step 15 的 `annotated_list.rds`，对象名使用 `annotated_list`。

不要把单个循环中的临时变量 `s`、`obj` 或 `seob` 当成整个阶段的最终对象。它们只是当前正在处理的一个样本或一个组织；列表对象才保存了全部结果。

## 七、后续差异表达分析应如何理解重复

Step 14 将同组 Rep1、Rep2 放入共同聚类空间，是为了让两个重复采用相同的 cluster 和细胞类型定义。它没有取消生物学重复，也没有把两个重复变成一个统计学重复。

后续做正式差异表达时：

- `cell_type` 用于确定比较的是哪类细胞。
- `sample` 或 `replicate` 用于保留生物学重复身份。
- 如果比较条件之间的表达差异，优先按“样本 × 细胞类型”汇总 pseudobulk counts，再用能够建模生物学重复的方法分析。
- 不应把同一细胞类型中的每个细胞直接当成彼此独立的生物学重复。

当前每个组只有 Rep1、Rep2 两个重复，统计功效和离群值判断能力有限。因此显著性结果需要同时报告效应大小、重复一致性和细胞数量，并谨慎解释。

## 八、几个常见误区

### `NormalizeData` 多次运行会不会累计修改 counts

不会。`NormalizeData` 从 RNA `counts` 计算标准化的 `data` layer，不会把 counts 改成已经标准化的数值。Step 13 保存前只保留 counts，Step 14 对合并后的新对象重新标准化是必要步骤。

### `JoinLayers` 是否等于合并生物学重复

不等于。`merge` 先把 Rep1、Rep2 的细胞放到同一个 Seurat 对象中；`JoinLayers` 只是把 Seurat v5 合并后分开的 counts layers 合成统一的 counts layer，方便后续 RNA 分析。每个细胞属于哪个重复仍由 `sample` 标记。

### cluster 是否就是细胞类型

不是。cluster 是表达相似细胞的计算分组，一个细胞类型可以对应多个 cluster，一个 cluster 也可能因证据不足而暂时无法准确命名。Step 15 的工作才是根据作者 marker 和其他证据把 cluster 解释为细胞类型。

### clustree 能否自动给出最佳 resolution

不能。clustree 显示不同 resolution 下 cluster 如何分裂，可用于发现稳定分支和过度分裂，但最终 resolution 仍需结合 marker 特异性、UMAP、cluster 大小、两个重复的贡献和生物学合理性人工选择。

### 是否需要把 11 个组织或时期合成一个对象才能注释

不需要。当前流程按组织或时期分别聚类和注释，更容易使用器官特异 marker。若以后需要绘制跨器官总图谱，可以在保留 `analysis_group`、`sample` 和 `cell_type` 的前提下另建整合对象；这属于新的下游步骤，不应覆盖当前按器官保存的 `annotated_list`。

## 九、不要混淆两套编号

项目目录中还可能出现作者原仓库的 `13.*`、`14.*`、`15.*` 文件。它们是作者下游分析脚本的原始编号，与本项目重新整理的 `Step13_*`、`Step14_*`、`Step15_*` 不是同一阶段。

本项目当前流程应以文件名以 `Step13_`、`Step14_`、`Step15_` 开头的脚本及本文档为准。作者原始脚本主要用于核对论文方法和参考实现，不应仅凭编号直接接在当前 Step 15 后运行。
