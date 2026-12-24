> 文件已按流程归类。请先阅读 [分类总说明](../../README_分类说明.md)。本文中未带目录的脚本名，请到同流程的 `scripts/` 或 `legacy_scripts/` 查找；服务器输入和结果路径保持原样。

# 水稻单细胞多组学：2026年重新分析

## 目的

从 Step 13 开始重新分析，使用与当前软件版本相适配的方法。作者原始代码和既有分析结果保留。年份不代表一种固定算法，具体标准化、双胞识别、整合和统计方法将逐步确定并记录版本、参数及选择依据。

## 目录

- `../scripts/`：自主分析流程的 Seurat v5 代码，从 Step 13 开始。
- `../legacy_scripts/`：较早的自编分析脚本。
- `../archived_copies/`：原 reference_scripts 中属于自主分析流程的原样副本。CellBender 和共用 marker 脚本的副本已放入各自流程，不要直接批量执行历史副本。
- `../../archives/reference_scripts_source_sha256.tsv`：此前历史副本的原始 SHA256 记录。

## 输入与输出安排

本地代码目录：`/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026`。

Linux 端建议使用对应代码目录：`/public/home/liuzhongpeng/rice_singlecell_atlas/rice_analysis_2026/original_pipeline/scripts`。

新脚本后续统一将结果写入 `/public/home/liuzhongpeng/rice_singlecell_atlas/results/analysis_2026/` 下各步骤的子目录，避免覆盖既有结果。本次没有访问 Linux、创建远程目录或改变旧脚本的路径。

新增独立的作者公开对象分析：`../../author_obj_pipeline/scripts/Step19_hdWGCNA_Author_obj.R`，输入为作者 `GSE232863_scRNA_omics.Rds`，保存8器官网络、全部RNA基因表达、metacell表达及模块成员表达。输入、输出和矩阵含义见 [README_Step19_作者对象hdWGCNA.md](../../author_obj_pipeline/docs/README_Step19_作者对象hdWGCNA.md)。此脚本不读取本轮 Step13–15 结果。

新增 `../../cellbender_pipeline/scripts/Step14D_Compare_author_cell_counts_CellBender_v5.R`，在CellBender版Step13、Step14完成后比较7个阶段数量与用户附件中的作者8器官最终细胞数，输出差值、百分比、PDF和阶段表。见 [Step14D说明](../../cellbender_pipeline/docs/README_Step14D_CellBender细胞数比较.md)。

Step 13 已选择原 Cell Ranger ARC filtered 矩阵作为输入：

- 每个样本读取 `results/cellranger_arc/<样本>/outs/filtered_feature_bc_matrix/`，只提取 `Gene Expression`，与旧 Step13 的读取方式一致。
- 原版Step13读取ARC filtered矩阵；新增的 `../../cellbender_pipeline/scripts/Step13_QC_DoubletFinder_CellBender_v5.R` 读取已经生成的 `cellbender_output_filtered_seurat.h5`，并将结果另存到CellBender版Step13目录。posterior H5、检查点和条形码 CSV 不能替代计数矩阵。CellBender批处理、输入输出和后续路径切换见 [README_CellBender衔接说明.md](../../cellbender_pipeline/docs/README_CellBender衔接说明.md)。

## 新 Step 13 的使用

脚本：`../scripts/Step13_QC_DoubletFinder_v5.R`。

参考用户指定教程的 [质控](http://ftp.genek.cn:8888/20241015_Njxlasdx/_site/202_质控和过滤.html)、[标准化](http://ftp.genek.cn:8888/20241015_Njxlasdx/_site/203_数据标准化.html) 和 [双胞过滤](http://ftp.genek.cn:8888/20241015_Njxlasdx/_site/207_过滤双胞.html) 章节。教程名称是“单细胞转录组2024”，其中介绍 Seurat v5；本目录的2026指重新分析年份。

运行前将脚本上传到 Linux 对应的 `rice_analysis_2026/original_pipeline/scripts/`，并激活包含 Seurat v5、DoubletFinder、ggplot2、patchwork、future 的 R 环境。脚本自动记录 `sessionInfo.txt`。

```bash
Rscript /public/home/liuzhongpeng/rice_singlecell_atlas/rice_analysis_2026/original_pipeline/scripts/Step13_QC_DoubletFinder_v5.R
```

执行顺序：

1. 读取22个样本，每个样本单独建立 RNA Assay5 对象。
2. 建对象时 `min.cells = 0`，保留稀有基因。与旧版本的50不同：已确认旧阈值会删除低检出率的作者 marker。输入文件未变，但保留的基因集合改变，QC统计也可能改变。
3. 保留旧代码的 `nFeature_RNA > 200`、`< 8000` 和基因数、UMI中位数±3倍MAD；接着追加 `nFeature_RNA >= 500`、`nCount_RNA >= 1000`。这是论文下限叠加原有过滤，并非仅使用论文两个下限。
4. 使用默认 v2 `SCTransform` 建立 SCT assay，再运行 PCA、临时聚类和 UMAP。不叠加 NormalizeData、FindVariableFeatures、ScaleData。
5. 使用 `sct = TRUE` 扫描 pK，取有限 BCmetric 的最大值。这是 pK 的选择，不是自动选择最佳 resolution。
6. 沿用旧脚本的作者 `double_rate.txt` 及超范围时7.6%的回退值；这是一项经验估计，不能从该表确认每个建库真实双胞率。临时 resolution 0.5 用于 `modelHomotypic`，会影响修正后的预期双胞数量。
7. 直接使用修正后的 nExp 运行一次 DoubletFinder，而不是旧版本的两次调用。将最终分类统一存入 `doublet` 列，再保留 Singlet。
8. 保存只包含 RNA counts 的对象列表。临时 SCT assay、PCA、UMAP、图和临时聚类列移除；双胞评分与分类仍保留在 metadata，完整过滤前 metadata 另存CSV。第14步需要对合并后的 Singlet 重新建立共同空间。

教程有些示例不可直接照搬：当前 DoubletFinder 源码首次运行应使用 `reuse.pANN = NULL`，而不是页面上的FALSE；水稻 LOC ID 不能直接套用人类MT基因列表；SCTransform负责表达预处理，不等于已经整合或消除重复之间的批次效应。

为了容易阅读，脚本用一个普通 `for` 循环依次处理样本，`paramSweep` 使用1个工作进程；这不是原脚本的11样本并行版。DoubletFinder的距离矩阵仍需要较大内存。每个样本完成即保存自己的RDS，全部完成后再保存总列表。

结果目录：`results/analysis_2026/step13_QC_DoubletFinder/`。

- `<样本>/<样本>_QC_DoubletFinder.rds`：单样本 Singlet 对象。
- `<样本>/QC_before_after.pdf`：QC前后基因数、UMI分布。
- `<样本>/pK_scan.csv`、`pK_default.pdf`：pK扫描数据和图。
- `<样本>/Doublet_UMAP.pdf`：去双胞前的分类位置。
- `<样本>/metadata_before_doublet_removal.csv`：去双胞前的完整metadata。
- `all_samples_QC_DoubletFinder.rds`：22个对象构成的命名 `seob_list`，供新第14步读取。
- `all_samples_doublet_summary.csv`：各阶段细胞数、最终双胞数及参数。
- `sessionInfo.txt`：实际运行环境版本。

## 新 Step 14 的使用

脚本：`../scripts/Step14_Merge_replicates_SCT_v5.R`。输入为新 Step13 的 `all_samples_QC_DoubletFinder.rds`，输出位于 `results/analysis_2026/step14_merge_replicates/`。

一个普通循环依次提取同组织/时期的Rep1和Rep2，merge后JoinLayers合并RNA counts，再运行SCTransform v2、PCA、邻居图、UMAP和候选聚类。按照用户要求，`conserve.memory = FALSE` 使用Seurat默认设置，不启用节省内存模式；最终11个对象仍会保存在内存中的group_list。

默认3000个高变基因、50个PC，使用前30个PC；候选resolution为0.1–0.5、间隔0.05，图展示0.1、0.2、0.3。修改候选范围时，展示参数也要选择范围内的值。

每个组织输出三个PDF：`UMAP_resolutions.pdf`、`UMAP_replicates.pdf`、`clustree.pdf`，以及单组织候选对象RDS。全部完成后保存 `all_tissues_resolution_candidates.rds`，内容为11个组织/时期组成的命名group_list。SCT、RNA counts、PCA、UMAP、图和所有候选聚类都保留。

此步骤建立SCT预处理后的共同PCA空间，未进行批次整合。结合按sample上色的UMAP检查重复分布；仅凭两个重复未完全重叠不能认定存在批次问题，仍需结合QC和细胞类型证据。

第15步先挑选候选resolution，再用作者marker人工注释。聚类列前缀现在是 `SCT_snn_res.`；默认assay是SCT。`seurat_clusters`对应最后一次候选聚类，不是已选定的最佳结果。原Step15硬编码的RNA聚类列前缀和RNA表达assay需要调整，新Step15尚待编写。

```bash
Rscript /public/home/liuzhongpeng/rice_singlecell_atlas/rice_analysis_2026/original_pipeline/scripts/Step14_Merge_replicates_SCT_v5.R
```

## 新 Step 14B：重复一致性检查

脚本：`../scripts/Step14B_Check_replicate_consistency_v5.R`。第14步结束后独立运行，读取新第14步的group_list，不覆盖输入RDS。

1. 按sample绘制RNA UMI和基因数分布，显示对数纵轴。
2. 使用AggregateExpression按sample对RNA原始counts求和，形成两个pseudobulk。尽管第14步采用SCT降维，这里仍使用RNA原始counts，避免混入SCT校正计数。
3. 按名称对齐Rep1、Rep2，兼容Seurat对样本名下划线的替换；转换为CPM，再计算log2(CPM+1)。至少一个重复达到1 CPM的基因参与Pearson计算；此筛选仅限相关性计算，不删除对象中的基因。
4. 各组织保存单独的QC PDF和Pearson PDF，并保存两张11组总览PDF和相关性统计CSV。

输出目录：`results/analysis_2026/step14B_replicate_QC/`。

- `<组织>/UMI_and_features_by_replicate.pdf`：两个重复的QC分布。
- `<组织>/pseudobulk_Pearson.pdf`：每个点为一个基因，副标题显示两个样本及Pearson r，红线为y=x参考线。
- `all_groups_UMI_and_features.pdf`：全部组织的QC分布总览。
- `all_groups_pseudobulk_Pearson.pdf`：全部组织的Pearson图总览。
- `pseudobulk_Pearson_summary.csv`：样本名称、细胞数、参与计算的基因数、CPM门槛及相关系数。

整体相关性是描述性检查，没有自动通过阈值。高相关性不能证明不存在批次效应，也不能保证每种细胞类型都一致；低相关性可能受细胞组成和样本质量影响。第15步注释后可以进一步按同一细胞类型比较两个重复。

```bash
Rscript /public/home/liuzhongpeng/rice_singlecell_atlas/rice_analysis_2026/original_pipeline/scripts/Step14B_Check_replicate_consistency_v5.R
```

## 新 Step 14C：作者 marker 是否存在

脚本：`../scripts/Step14C_Check_author_markers_v5.R`。第14步结束后独立运行，不需要选择 resolution，也不修改 group_list。

输入为新Step14的 `all_tissues_resolution_candidates.rds` 和旧Step15.1已经整理的 `results/step15_author_markers/author_markers.rds`。按 marker 表的 analysis_group 与对象名称匹配，只检查对应器官/时期的 marker，不拿其他器官的 marker 混合判断。

分别检查 RNA counts 和 SCT data 中是否存在对应基因，同时从 RNA 原始 counts 统计阳性细胞数（counts > 0）和总 UMI。使用 LayerData 读取实际的表达矩阵，而不只检查 assay 的总体行名：[SeuratObject 官方说明](https://satijalab.github.io/seurat-object/reference/Layers.html)。

输出目录：`results/analysis_2026/step14C_marker_check/`。

- `<器官/时期>_marker_check.csv`：每个器官的 marker 检查明细。
- `all_markers_check.csv`：11个对象的检查明细总表；保留 marker 对应的细胞类型。
- `marker_check_summary.csv`：各器官 marker 的 RNA/SCT 存在数、缺失数及 RNA 全零基因数；同一器官的同一基因只计一次。
- `missing_markers.csv`：RNA counts 或 SCT data 中缺失的 marker；没有缺失时仍保存带列名的空表。

`in_RNA`、`in_SCT` 中 TRUE 表示矩阵中存在该基因，FALSE 表示缺失。positive_cells、total_UMI 为 NA 表示 RNA 中没有该基因，为0表示基因存在但在当前保留的细胞中完全不表达。RNA存在而SCT缺失可能与SCT处理的基因筛选有关；本检查不能单独证明具体删除原因。marker缺失或不表达也不能直接证明对应细胞类型不存在。

```bash
Rscript /public/home/liuzhongpeng/rice_singlecell_atlas/rice_analysis_2026/original_pipeline/scripts/Step14C_Check_author_markers_v5.R
```

## 新 Step 15：自动生成候选注释

脚本：`../scripts/Step15_Auto_candidate_annotation_v5.R`。每次修改 `sample <- samples[1]` 的下标和 `RESOLUTION`，选择当前组织。本轮选择需参考新Step14结果。

输入为新Step14的group_list，以及旧Step15.1已经整理好的 `results/step15_author_markers/author_markers.rds`。不必重新找marker。新Step14使用SCT，因此评分和DotPlot使用SCT的data；RNA counts仍保留。

候选规则是本项目的简单启发式方法，不是论文原方法或已经校准的分类模型：DotPlot对同一marker在不同cluster间的平均表达进行标准化；只取正向部分，乘SCT data中的表达比例，再对同类型可用marker求平均。每个cluster按类型分数排序。恒定表达产生的非有限标准化值按0分处理。低于分数0.10、平均表达比例10%、候选分差0.05，或最佳类型的marker不完整时加Low_；所有得分为0时标记Unassigned。规则可调整，只用于提示复核。

相对表达分数会受cluster集合和resolution影响，不宜作为跨组织或跨resolution的统一置信概率。同一基因对多个类型都作marker时可能出现并列候选。完全缺失marker的类型无法参与排名；不能因此断定这些细胞类型不存在。`pct_expressed`是同类型各marker的平均表达比例，不是该类型细胞占比，也不是原RNA阳性率。

此初版生成候选，不单独验证每个cluster在两个重复中的marker一致性。确认前要结合缺失marker记录、两种候选分数和原始RNA/重复表达证据。一个marker也能产生高分，因此任何不带Low_的标签仍需要人工确认。

输出目录：`results/analysis_2026/step15_candidate_annotation/<组织>/res_<值>/`。

- `candidate_annotation.csv`：每个cluster的候选、第二候选、得分、差值、marker覆盖、细胞数和复核提示。
- `all_type_scores.csv`：所有可评分类型在每个cluster中的分数。
- `marker_expression.csv`：DotPlot使用的表达统计和单marker得分。
- `missing_markers.csv`：当前SCT data里缺失的marker。
- `candidate_annotation.pdf`：cluster UMAP、候选UMAP和marker DotPlot。
- `<组织>_candidate_annotation.rds`：包含candidate_type列的对象。未建立最终cell_type列，也未覆盖Step14输入RDS。

已通过语法检查，并用小型示例运行脚本中的实际评分和候选循环，检查清晰候选、低表达、并列及全无特异信号等情况。本地没有Seurat，完整绘图和真实数据流程尚未运行。

## 从 Step 13 开始的顺序

1. Step 13：读取单样本 RNA counts，细胞 QC、双胞识别，保留 Singlet 及样本信息。
2. Step 14：同组织/时期 Rep1、Rep2 建立共同空间，检查重复一致性和候选聚类。
3. Step 15：使用作者 marker，人工核对细胞类型，保存注释对象列表。
4. 后续：先明确比较问题，再选择差异表达、共表达网络或 ATAC 调控分析。

这是分析安排，不是已经完成的方法迁移。现有 resolution、cluster 编号和人工映射不能直接认定为重新分析后的最终结果。

## 当前进度

已创建独立代码目录、备份现有脚本，并写好新Step13、Step14、Step14B及Step15候选注释脚本。已进行本地语法和部分小型示例检查，未在Linux数据上实际运行。新Step15最终人工确认流程及后续步骤尚待编写。
