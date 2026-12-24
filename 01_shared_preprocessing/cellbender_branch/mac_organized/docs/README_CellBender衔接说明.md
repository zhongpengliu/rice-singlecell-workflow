> 文件已按流程归类。请先阅读 [分类总说明](../../README_分类说明.md)。本文中未带目录的脚本名，请到同流程的 `scripts/` 或 `legacy_scripts/` 查找；服务器输入和结果路径保持原样。

# CellBender 结果衔接 Seurat v5

## 当前状态

用户贴出的目录显示，22个样本都有 `cellbender_output_filtered.h5`、`cellbender_output_filtered_seurat.h5`、metrics和report文件，说明去背景计数矩阵已经生成。文件存在不能替代运行质量检查；仍应查看报告中的警告和训练曲线。当前 `Step13_QC_DoubletFinder_v5.R` 读取的是Cell Ranger ARC filtered矩阵，尚未使用这些去背景结果。

CellBender改变计数，并重新判断哪些条形码包含细胞；它不是Seurat标准化，也不能保证与作者得到相同细胞数。`filtered.h5`保留模型认为含细胞的条形码，仍需在Step13进行QC和去双胞：[CellBender 官方说明](https://cellbender.readthedocs.io/en/latest/usage/index.html)。

## Step 12：运行或检查 CellBender

脚本：`../scripts/Step12_CellBender_CPU.slurm`。

输入为各样本 `results/cellranger_arc/<样本>/outs/raw_feature_bc_matrix.h5`，包含空液滴。输出仍放在既有 `results/cellbender_qc/<样本>/outs/`。已有filtered计数矩阵时跳过训练；缺少Seurat兼容矩阵时提取 `/matrix`；已有最终矩阵时不重新转换，最后检查H5的基本矩阵结构。这个结构检查不评价去背景模型的效果。

沿用此前的CPU环境 `cellbender-cpu`，10个CPU线程、50G内存、最多11个数组任务同时运行；没有额外降低并行数或开启新的省内存配置。运算参数为 `--exclude-feature-types Peaks`、`--fpr 0.01`、`--epochs 150`、MCKP及原有多CPU估计。`Peaks`不参与背景模型，输出中的Peaks计数可能仍保留，因此Step13只提取Gene Expression。[参数说明](https://cellbender.readthedocs.io/en/latest/reference/index.html)

既有 `cellbender-cpu` 环境此前已完成空分块修复和恢复计算；新脚本不自动修改安装环境，也不强制跳过检查点兼容性检查。如果遇到“有检查点但没有filtered矩阵”的旧失败样本，脚本停止该样本并提示使用之前核对输入匹配关系的 `Step12_cellbender_resume.slurm`。当前贴出的22个样本无需这个恢复分支。

上传到服务器后，确保logs目录存在，再提交：

```bash
mkdir -p /public/home/liuzhongpeng/rice_singlecell_atlas/logs
sbatch /public/home/liuzhongpeng/rice_singlecell_atlas/rice_analysis_2026/cellbender_pipeline/scripts/Step12_CellBender_CPU.slurm
```

你已经有全部最终矩阵，可以直接运行下一节的Step13，不必重新提交Step12。

## Step 13：使用 CellBender counts 重新QC和去双胞

脚本：`../scripts/Step13_QC_DoubletFinder_CellBender_v5.R`。

每个样本用 `Read10X_h5()` 读取 `results/cellbender_qc/<样本>/outs/cellbender_output_filtered_seurat.h5`；如果得到包含Gene Expression和Peaks的列表，只取Gene Expression。保留原v5脚本的基因命名、metadata、MAD、500 genes和1000 UMI下限、SCTransform、pK扫描、经验rate、同型双胞修正和一次DoubletFinder流程。所有统计都基于新的CellBender counts重新计算，不能沿用旧对象的pK、nExp或旧分类。

新增输入统计：`Cells_input`是CellBender过滤H5中的RNA条形码数；`Genes_in_matrix`是基因行数，可能包含全零基因；`Genes_expressed`是至少在一个输入条形码有表达的基因数。后两项不能与每个细胞的 `nFeature_RNA` 混为一谈。对象的 `misc$counts_source` 和 `misc$step13_parameters` 中记录了输入来源和文件路径。

```bash
Rscript /public/home/liuzhongpeng/rice_singlecell_atlas/rice_analysis_2026/cellbender_pipeline/scripts/Step13_QC_DoubletFinder_CellBender_v5.R
```

使用原Step13所需的Seurat v5和DoubletFinder R环境，而不是只安装CellBender的Python环境。输入名称表仍是此前的 `author_code/Single_cell_multiomics_in_rice/data/double_rate.txt`。

新结果另存至 `results/analysis_2026/step13_QC_DoubletFinder_cellbender/`，包括22个样本的QC图、pK、双胞结果，以及 `all_samples_QC_DoubletFinder.rds` 和 `all_samples_doublet_summary.csv`。已有ARC版Step13结果保留。

## Step 14–15：直接运行新脚本

以下五个脚本均为新文件，已配置CellBender版输入和各自的新输出目录，无需编辑原来的14–15脚本。作者marker仍共用Step15.1已经整理的 `results/step15_author_markers/author_markers.rds`，与是否去背景无关。

1. `../scripts/Step14_Merge_replicates_SCT_CellBender_v5.R`：读取CellBender版Step13的22个Singlet对象；合并同器官/时期的Rep1、Rep2，建立SCT、PCA、邻居图、UMAP和候选聚类。沿用3000高变基因、50个PC、前30个PC及0.1–0.5候选resolution；按照用户要求使用 `conserve.memory = FALSE`。输出目录为 `results/analysis_2026/step14_merge_replicates_cellbender/`；总列表为 `all_tissues_resolution_candidates.rds`。
2. `../scripts/Step14B_Check_replicate_consistency_CellBender_v5.R`：读取新的Step14总列表，检查重复之间的UMI/基因数分布和pseudobulk相关性，生成各器官PDF、两张总览PDF和相关性CSV。此版本的RNA counts来自CellBender去背景计数，不是原ARC计数，也不是SCT校正计数。输出目录为 `results/analysis_2026/step14B_replicate_QC_cellbender/`。
3. `../scripts/Step14C_Check_author_markers_CellBender_v5.R`：读取新的Step14总列表，按器官/时期检查作者marker在RNA counts和SCT data中是否存在，统计去背景RNA counts中的阳性细胞数和总UMI。输出目录为 `results/analysis_2026/step14C_marker_check_cellbender/`。
4. `../scripts/Step14D_Compare_author_cell_counts_CellBender_v5.R`：汇总Cell Ranger filtered、CellBender输入、建对象、MAD、最终QC、Singlet及Step14数量；同器官两个重复求和后与附件中的作者8器官总数比较。输出阶段表、差值、百分比、三张PDF及四页总报告；SP3/SP4/SP6无作者参照时保留NA。输出目录为 `results/analysis_2026/step14D_author_cell_counts_cellbender/`，详见 [Step14D说明](README_Step14D_CellBender细胞数比较.md)。
5. `../scripts/Step15_Auto_candidate_annotation_CellBender_v5.R`：读取新的Step14总列表，用SCT表达和作者marker生成候选注释、DotPlot、UMAP、候选标签RDS及评分CSV。输出目录为 `results/analysis_2026/step15_candidate_annotation_cellbender/<器官>/res_<resolution>/`。本脚本与此前v5候选脚本相同，保存的是 `candidate_type`，尚不是人工确认后的 `cell_type` 或最终annotated_list。

运行Step14、14B、14C、14D：

```bash
Rscript /public/home/liuzhongpeng/rice_singlecell_atlas/rice_analysis_2026/cellbender_pipeline/scripts/Step14_Merge_replicates_SCT_CellBender_v5.R
Rscript /public/home/liuzhongpeng/rice_singlecell_atlas/rice_analysis_2026/cellbender_pipeline/scripts/Step14B_Check_replicate_consistency_CellBender_v5.R
Rscript /public/home/liuzhongpeng/rice_singlecell_atlas/rice_analysis_2026/cellbender_pipeline/scripts/Step14C_Check_author_markers_CellBender_v5.R
Rscript /public/home/liuzhongpeng/rice_singlecell_atlas/rice_analysis_2026/cellbender_pipeline/scripts/Step14D_Compare_author_cell_counts_CellBender_v5.R
```

查看新Step14的clustree和UMAP后，只在新的Step15中选择当前对象和resolution；默认 `sample <- samples[1]` 是Culm，`RESOLUTION <- 0.15` 是可编辑起始值，不是自动选出的最佳值。CellBender改变了细胞集合和表达数据，旧resolution及cluster对应关系需要重新核对。

```bash
Rscript /public/home/liuzhongpeng/rice_singlecell_atlas/rice_analysis_2026/cellbender_pipeline/scripts/Step15_Auto_candidate_annotation_CellBender_v5.R
```

候选规则仍为MIN_SCORE=0.10、MIN_PCT=10%、MIN_GAP=0.05，证据不足加Low_，没有正向支持记为Unassigned。这些是提示规则，不是作者参数或置信概率；最后需要人工检查marker和重复间的一致性。

## 本地验证范围

已检查Slurm脚本的Bash语法、内嵌Python语法以及R脚本语法。未在本机训练CellBender或运行Seurat数据分析；本次没有访问服务器或提交Slurm任务。
