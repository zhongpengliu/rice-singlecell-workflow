# 水稻单细胞多组学分析流程

**[从这里进入 Rice SCENIC 工作流](06_scenic/04_workflow_scenic_pixi/README.md)**　·　[快速入门](06_scenic/04_workflow_scenic_pixi/QUICKSTART.md)　·　[完整步骤](06_scenic/04_workflow_scenic_pixi/WORKFLOW.md)　·　[版本与兼容性](06_scenic/04_workflow_scenic_pixi/05_tests/67_integration.md)

本仓库同时保留原研究的分析代码和独立维护的 Pixi 工作流。运行新版时请先进入 `06_scenic/04_workflow_scenic_pixi/`，以该目录中的 `pixi.toml` 和 `pixi.lock` 为准。下方历史归档使用另一套步骤编号和路径。

## 选择入口

| 你的目的 | 先看这里 |
|---|---|
| 没有正式数据，先验证软件和流程 | [Linux 安装](06_scenic/04_workflow_scenic_pixi/QUICKSTART.md#准备软件)与[25 条模拟候选练习](06_scenic/04_workflow_scenic_pixi/05_tests/validation/README.md) |
| 从水稻图谱推断调控网络 | [参考原件](06_scenic/04_workflow_scenic_pixi/01_reference/README.md)、[数据库](06_scenic/04_workflow_scenic_pixi/02_database/README.md)、[表达矩阵](06_scenic/04_workflow_scenic_pixi/03_expression/README.md)与[修正后的 ctx 入口](06_scenic/04_workflow_scenic_pixi/04_network/docs/32_ctx.md) |
| 已有网络，需要解释候选关系 | [下游分析](06_scenic/04_workflow_scenic_pixi/06_downstream/README.md)、[DAP-seq 验证](06_scenic/04_workflow_scenic_pixi/07_validation/README.md)、[样本核查](06_scenic/04_workflow_scenic_pixi/08_sample_audit/README.md)与[候选分级和可视化](06_scenic/04_workflow_scenic_pixi/09_candidate_prioritization/README.md) |
| 从已完成的图谱结果接着做第 61–66 步 | [核对 27 份输入](06_scenic/04_workflow_scenic_pixi/09_candidate_prioritization/v2/docs/inputs.md)，再按[同一运行名逐项计算](06_scenic/04_workflow_scenic_pixi/09_candidate_prioritization/v2/docs/commands.md) |

**版本提示**　本次整合以 `scenic-v4-pixi` 的维护提交为基线，新增 09 V2 与第 67 步发布前检查，尚未单独发布。[v4.0.0 正式附件](https://github.com/zhongpengliu/rice-singlecell-workflow/releases/tag/v4.0.0)保留第 01–53 步及第 52 步教学材料。要使用第 61–66 步，请确认所在副本含 `09_candidate_prioritization/v2/README.md`。正式图谱、参考数据库与真实报告请在本地准备。

RAP–MSU 下载站维护时，可[离线导入同版原件](06_scenic/04_workflow_scenic_pixi/01_reference/docs/08_reference.md#离线导入)。[MIT 许可](06_scenic/04_workflow_scenic_pixi/LICENSE.md)仅涵盖工作流中 `zhongpengliu` 有权授权的原创代码。历史目录与 `MANIFEST.tsv` 保留原归档含义。

## 原研究与历史归档

本仓库整理水稻单细胞多组学项目的分析代码和说明，范围从下载公共数据 [GEO GSE232863](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE232863)（BioProject [PRJNA974167](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA974167)，论文 [*A single-cell multi-omics atlas of rice*](https://www.nature.com/articles/s41586-025-09251-0)）开始，经过共用前处理（Step 1–12）、第一轮自己的质控和手动注释（Step 13–18）、9 月 14 日改用作者细胞和作者注释的重跑（`analysis_2026`，Step 13、14、14B、19），一直到 pySCENIC 的 metacell 表达矩阵、GRN、cisTarget（ctx）、AUCell 和下游分析。

仓库只保存脚本（R、Python、Shell、Slurm）、配置文件（YAML）和分析说明（Markdown、少量 CSV 记录）。**不包含**测序原始数据、RDS/loom/h5 对象、参考基因组、motif 数据库和结果文件。数据需要按下文路径自行准备。

> 早期版本保留了原服务器的绝对路径，换到其他机器时需按实际位置修改。新版 Pixi 项目中的命令请在该子目录下执行。

## 数据来源

- 公共数据：GSE232863 / PRJNA974167。共 129 个 SRR，其中 31 个 RNA-Seq、98 个 ATAC-seq，组成 22 个 Multiome 样本（11 个组织/时期 × Rep1/Rep2）。见 `01_shared_preprocessing/docs/README_Step01_to_Step07_中文说明.md`。
- 作者对象：GEO 提供的 `GSE232863_scRNA_omics.Rds`。重跑时用它提取作者保留的细胞条形码和细胞类型注释。
- 作者代码：GitHub `dongwei-2023/Single_Cell_Multiomics_in_Rice`。**作者代码没有收进本仓库。**

## 目录说明

| 目录 | 内容 |
| --- | --- |
| `00_download/` | SRA 下载脚本（`download_all_sra.sh`、`_v2.sh`、`_v3.sh`，v3 是最后一版）、SRR 清单 `SRR_Acc_List.txt`；`early_ENA_attempt/` 是早期从 ENA 下载 FASTQ 的脚本 |
| `01_shared_preprocessing/` | 共用前处理 Step 1–12。`server_original/` 是服务器上实际存放的版本；`mac_organized/` 是 Mac 上 9 月 13–14 日整理改写的版本；`docs/` 是各步骤中文说明；`cellbender_branch/` 是 CellBender 去背景分支 |
| `02_round1_own_annotation/` | 第一轮（9 月 1–12 日）自己的 QC、DoubletFinder、重复合并和手动注释，Step 13–18，以及后续的 Step 19–22。`server_original/` 只有服务器根目录保留的 Step13、Step14 两个脚本；`mac_legacy_scripts/` 是 Mac 保存的版本；`recovered_from_rstudio_unsaved/` 是从服务器 RStudio 未保存缓冲区找回的 Step 15.2 手动注释等脚本；`docs/` 是说明 |
| `03_author_annotation_rerun/` | 9 月 14 日重跑：Step 13 按作者细胞读取 ARC raw，Step 14 用 SCT 合并成 8 个器官，Step 14B 检查重复一致性，另有条形码匹配和作者细胞数检查脚本。这些脚本只在 Mac 本地找到 |
| `04_hdwgcna_step19/` | Step 19 hdWGCNA（作者注释版本和作者对象版本）、Step 19B 导出平均表达、Step 19C 下游分析及 `step19c_modules/` |
| `05_parallel_branches/` | 平行分支：`own_qc_v5_seurat5/` 是自己 QC 路线的 Seurat v5 重写版；`cellbender_downstream/` 是 CellBender 去背景后的下游；`branch_c_ATAC/` 是 ATAC 分支（Step 20–22） |
| `06_scenic/` | SCENIC 各版本，见下一节 |
| `90_archive/` | 历史副本和备份，仅供对照 |
| `docs/` | `mac_project/`：Mac 项目的 README、HANDOFF、分类说明、迁移记录和资料核查笔记；`migration_20261124/`：11 月 24 日把依赖文件迁到 `workflow_singlecell_v2` 的验收摘要 |
| `MANIFEST.tsv` | 原归档的文件位置、阶段、大小、修改时间、md5 和备注 |

### SCENIC 各版本

| 目录 | 版本 | 与最终结果的关系 |
| --- | --- | --- |
| `06_scenic/00_earlier_scenic_sep/author_obj_pipeline_scenic/` | 9 月的早期 SCENIC（Step 23 系列） | 早期版本 |
| `06_scenic/00_earlier_scenic_sep/scenic_reproduce_server/` | 10 月初服务器上的从头复现版本 | 早期版本 |
| `06_scenic/00_earlier_scenic_sep/workflow_singlecell_server_nov10/` | 服务器 `workflow_singlecell/`，11 月 10 日的统一版 | 早期版本 |
| `06_scenic/00_earlier_scenic_sep/workflow_singlecell_v1_nov23_mac/` | Mac 上的 `rice_singlecell_atlas_v1/workflow_singlecell`（11 月 23 日） | 早期版本 |
| `06_scenic/01_reference_db_and_metacells_v2_stepbystep/` | `scenic_v2_stepbystep`：参考库构建（TSS、CISBP、PlantTFDB、合并参考）和 03 metacell 表达矩阵 | **原批次最终 SCENIC 用的 metacell loom 由这里的脚本生成** |
| `06_scenic/02_scenic_v2_home_grn_to_downstream/` | `scenic_v2_home`：11 月 18 日新建的独立目录，seed 42，从 GRN 重算到 07/08 下游 | **原批次最终 SCENIC 结果所在的版本** |
| `06_scenic/03_workflow_singlecell_v2_nov25/` | `rice_singlecell_atlas_v1/workflow_singlecell_v2`：11 月 24–25 日的迭代候选版 | 按它自己的 README，只做了代码、路径和小型合成测试，没有跑真实数据，**不是最终结果的来源** |
| [`06_scenic/04_workflow_scenic_pixi/`](06_scenic/04_workflow_scenic_pixi/README.md) | Pixi 环境、MSU7 建库、metacell、网络、活性、DAP-seq 验证、样本核查、候选分级、可视化、教学和公开源码复检 | **第 67 步整合候选** |

原归档的版本关系可在 `scenic_v2_home/README.md` 核对。该批次的 GRN 使用 `scenic_v2_stepbystep/03_expression/01_metacells/05_expression_for_scenic.loom`，ctx、AUCell 和下游配置使用这份 Loom 以及 `scenic_v2_home` 下 `run_01_seed42` 的输出。

## 流程总览

```mermaid
flowchart TD
    A[00 下载 SRA<br/>GSE232863 / PRJNA974167] --> B[01 Step 1-7 metadata]
    B --> C[Step 8 SRA 转 FASTQ]
    C --> D[Step 9 ARC 文库 CSV]
    D --> E[Step 10 Cell Ranger ARC]
    E --> F[Step 11-12 结果检查与 QC 汇总]
    F --> G[02 第一轮 Step 13-18<br/>自己 QC + 手动注释]
    F --> H[03 重跑 Step 13<br/>作者细胞 + ARC raw]
    H --> I[Step 14 合并为 8 器官 SCT<br/>annotated_list.rds]
    I --> J[Step 14B 重复一致性]
    I --> K[04 Step 19 hdWGCNA]
    I --> L[06 metacell loom<br/>scenic_v2_stepbystep 03]
    L --> M[GRN seed 42<br/>scenic_v2_home 04]
    M --> N[ctx 05]
    N --> O[AUCell 06]
    O --> P[下游 07 / 08]
```

## 步骤表

表中的“服务器结果位置”是脚本里写的输出路径，相对于服务器项目根目录 `$HOME/rice_singlecell_atlas/`，除非另有说明。

### 下载与共用前处理

| 步骤 | 仓库内主要脚本 | 输入 | 输出 |
| --- | --- | --- | --- |
| 下载 SRA | `00_download/download_all_sra_v3.sh`（早期版本 `download_all_sra.sh`、`_v2.sh`） | `SRR_URL.tsv`（下载链接表，未收入仓库） | `sra/` 下的 `.sra` 文件和校验日志 |
| 早期 ENA 尝试 | `00_download/early_ENA_attempt/download_all_raw.sh` | `raw_data/metadata/ENA_RunTable.tsv` | `raw_data/fastq/` |
| Step 1–7 metadata | `01_shared_preprocessing/server_original/01_07_make_metadata.py`；Mac 版 `mac_organized/scripts/Step01_07_make_metadata.py` | `SraRunTable.csv`、`metadata/GSE232863_family.soft.gz` | 样本与测序文库对应的 metadata 表 |
| Step 8 SRA 转 FASTQ | `01_shared_preprocessing/server_original/08_sra_to_fastq.sh`、`08_sra_to_fastq.slurm` | `sra/`、Step 1–7 的逐 SRR 清单 | `fastq/`（GEX、ATAC FASTQ） |
| Step 9 ARC 文库输入 | `01_shared_preprocessing/server_original/09_make_libraries_csv.py` | Step 8 的 FASTQ 和清单 | 22 个样本的 libraries CSV |
| Step 10 Cell Ranger ARC | `01_shared_preprocessing/server_original/10_cellranger_arc_all.slurm`（测试用 `10_cellranger_arc_test.slurm`） | 22 个 libraries CSV、参考 | `results/cellranger_arc/<样本>/outs/` |
| Step 11 结果检查 | `01_shared_preprocessing/server_original/11_check_cellranger_arc_results.py` | `results/cellranger_arc/` | 终端检查结果 |
| Step 12 QC 汇总 | `01_shared_preprocessing/server_original/12_collect_cellranger_arc_QC.py` | 各样本 `outs/summary.csv` | `metadata/cellranger_arc_QC.tsv` |
| Step 12 CellBender（分支） | `01_shared_preprocessing/cellbender_branch/server_original/12_cellbender_cpu.slurm` 等 | ARC 原始矩阵 | `results/cellbender_qc/` |

### 第一轮：自己的 QC 和手动注释（9 月 1–12 日）

| 步骤 | 仓库内主要脚本 | 输入 | 输出 |
| --- | --- | --- | --- |
| Step 13 QC + DoubletFinder | `02_round1_own_annotation/server_original/Step13_QC_DoubletFinder_original.R`（Mac 版在 `mac_legacy_scripts/`） | `results/cellranger_arc/<样本>/outs/filtered_feature_bc_matrix/` | `results/step13_QC_DoubletFinder/`，`all_samples_QC_DoubletFinder.rds` |
| Step 14 按组织合并重复 | `02_round1_own_annotation/server_original/Step14_Merge_replicates_by_tissue_parallel.R` | Step 13 的 `all_samples_QC_DoubletFinder.rds` | `results/step14_merge_replicates/`，`all_tissues_resolution_candidates.rds` |
| Step 14B 重复一致性 | `02_round1_own_annotation/mac_legacy_scripts/Step14B_Check_replicate_consistency.R` | `all_tissues_resolution_candidates.rds` | 重复一致性检查结果 |
| Step 15.1 整理作者 marker | `01_shared_preprocessing/mac_organized/scripts/Step15_1_Prepare_author_markers.R` | 作者补充表 | `results/step15_author_markers/author_markers.rds` |
| Step 15.2 手动注释 | `02_round1_own_annotation/recovered_from_rstudio_unsaved/Step15_2_semiauto_manual_annotation__*.R`；`mac_legacy_scripts/Step15B_Apply_celltype_labels.R`、`Step15_Author_marker_plots.R` | Step 14 结果、作者 marker | `results/step15_manual_annotation/annotated_list.rds`（11 个组织/时期） |
| Step 16 注释质控 | `02_round1_own_annotation/mac_legacy_scripts/Step16_Annotation_quality_control.R` | 第一轮 `annotated_list.rds` | `results/step16_annotation_QC/` |
| Step 17 Leaf/Flag 与作者比较 | `02_round1_own_annotation/mac_legacy_scripts/Step17_Leaf_Flag_author_style_comparison.R` | 第一轮 `annotated_list.rds` | `results/step17_Leaf_Flag_author_style/` |
| Step 18 Leaf/Flag pseudobulk | `02_round1_own_annotation/mac_legacy_scripts/Step18_Leaf_Flag_AggregateExpression_DESeq2.R` | 第一轮 `annotated_list.rds` | `results/step18_Leaf_Flag_pseudobulk/` |

### 9 月 14 日重跑：作者细胞和作者注释（`analysis_2026`）

| 步骤 | 仓库内主要脚本 | 输入 | 输出 |
| --- | --- | --- | --- |
| Step 13 作者细胞 + ARC raw | `03_author_annotation_rerun/scripts/Step13_Read_ARC_raw_with_author_annotations.R` | ARC raw RNA 矩阵、作者对象 `GSE232863_scRNA_omics.Rds` | `results/analysis_2026/step13_author_cells_arc_raw/`：16 个样本 `<样本>_annotated.rds`、16 个样本的 `annotated_list.rds` |
| Step 14 合并为 8 器官（SCT） | `03_author_annotation_rerun/scripts/Step14_Merge_replicates_SCT_author_annotations_v5.R` | Step 13 raw 版 `annotated_list.rds` | `results/analysis_2026/step14_merge_replicates_author_arc_raw/`：8 个 `<器官>_annotated.rds` 和 8 器官的 `annotated_list.rds` |
| Step 14B 重复一致性 | `03_author_annotation_rerun/scripts/Step14B_Check_replicate_consistency_author_annotations_v5.R` | Step 14 的 8 器官 `annotated_list.rds` | `results/analysis_2026/step14B_replicate_QC_author_arc_raw/` |
| Step 19 hdWGCNA | `04_hdwgcna_step19/Step19_hdWGCNA_ARC_raw_author_annotations.R` | Step 14 结果 | `results/analysis_2026/step19_hdwgcna_author_arc_raw/` |
| Step 19B / 19C | `04_hdwgcna_step19/Step19B_Export_average_gene_expression.R`、`Step19C_hdWGCNA_downstream_analysis.R`、`step19c_modules/` | Step 19 结果 | 平均表达和模块下游结果 |

Step 14 输出的 8 器官 `annotated_list.rds` 是 SCENIC 构建 metacell 的输入。11 月 24 日它被迁到 `$HOME/rice_singlecell_atlas_v1/workflow_singlecell_v2/inputs/expression/annotated_list.rds`，原位置已没有这个文件（见 `docs/migration_20261124/`）。

### SCENIC

| 步骤 | 仓库内主要脚本 | 输入 | 输出 |
| --- | --- | --- | --- |
| 参考库：TSS | `06_scenic/01_reference_db_and_metacells_v2_stepbystep/scripts/01_extract_tss_fasta.py` | MSU7 基因组和 GTF | TSS 侧翼序列 FASTA |
| 参考库：CISBP / PlantTFDB / 合并 | `.../scripts/02_cisbp/`、`.../scripts/03_planttfdb/`、`.../scripts/04_combined/` | CISBP 3.10、PlantTFDB motif 资料 | 合并的 motif 参考 |
| cisTarget 排序库 | `scenic_v2_stepbystep/scripts/05_rankings/` 的脚本**没有收入**：服务器上这个目录现在只剩 `__pycache__`。排序库的建库和验证脚本可见 `06_scenic/03_workflow_singlecell_v2_nov25/modules/05_rankings/` 和早期版本目录 | 合并参考、TSS 序列 | `scenic_v2_stepbystep/02_cistarget_db/05_rankings/RiceCombined.genes_vs_motifs.rankings.feather`（ctx 配置里写的路径） |
| 03 metacell 表达矩阵 | `06_scenic/01_reference_db_and_metacells_v2_stepbystep/scripts/03_expression/01_build_metacells.R`、`run_03_expression.slurm`、`02_validate_expression.py` | Step 14 的 8 器官 `annotated_list.rds`（Seurat 5 对象列表） | `scenic_v2_stepbystep/03_expression/01_metacells/05_expression_for_scenic.loom`（27,979 基因 × 3,520 metacell）、`06_grn_TF_list.txt`、`02_metacell_metadata.tsv` |
| 04 GRN（GRNBoost2，seed 42） | `06_scenic/02_scenic_v2_home_grn_to_downstream/scripts/04_grn/01_run_grn_run01.py`、`run_04_grn_run01.slurm`、`02_validate_grn_run01.py` | metacell loom、TF 列表 | `scenic_v2_home/04_grn/01_adjacencies_run01/run_01_seed42/adjacencies.tsv` |
| 05 ctx | `06_scenic/02_scenic_v2_home_grn_to_downstream/scripts/05_ctx/01_run_ctx_run01.py`、`run_05_ctx_run01.slurm` | GRN 边表、排序库、loom | `scenic_v2_home/05_ctx/01_regulons_run01/run_01_seed42/02_ctx_regulons.tsv` |
| 06 AUCell | `06_scenic/02_scenic_v2_home_grn_to_downstream/scripts/06_aucell/01_run_aucell_run01.py`、`run_06_aucell_run01.slurm` | ctx regulon 表、loom | AUCell 结果（3,520 metacell × 133 regulon） |
| 07 下游 | `06_scenic/02_scenic_v2_home_grn_to_downstream/scripts/07_downstream/` | ctx regulon 表、AUCell、metacell metadata | `scenic_v2_home/07_downstream/`：regulon 导出（GMT/TXT）、汇总、器官活性图、TF–靶基因网络 |
| 08 下游扩展 | `06_scenic/02_scenic_v2_home_grn_to_downstream/scripts/08_downstream_ext/`：RAS 的 UMAP/PCA、方差分解、RSS、CSI 模块、CSI 切分 | AUCell、regulon 汇总、metadata | `scenic_v2_home/08_downstream_ext/run_01_seed42/` |
| 08 补充：TF–靶基因 | `06_scenic/02_scenic_v2_home_grn_to_downstream/scripts_in_output_dirs/08_downstream_ext/run_01_seed42/06_tf_target_importance/`、`06_scenic/02_scenic_v2_home_grn_to_downstream/scripts_in_output_dirs/08_downstream_ext/run_01_seed42/tf_target_correlation_examples/`、`06_scenic/02_scenic_v2_home_grn_to_downstream/scripts/tf_target_by_organ/tf_target_organ_cor.R` | regulon 与 GRN 边表、loom | TF–靶基因重要性和表达相关性结果 |

## 需要注意的地方

- **旧路径**：`scenic_v2_home` 的 `scripts/config.yaml`、`config_run01.yaml` 和 `config_source_readonly_copy.yaml` 里，`seurat_rds` 仍写着旧位置 `rice_singlecell_atlas/results/analysis_2026/step14_merge_replicates_author_arc_raw/annotated_list.rds`。这个文件现在在 `rice_singlecell_atlas_v1/workflow_singlecell_v2/inputs/expression/`。只有重建 metacell 时才会用到这个输入。仓库保留了原样，没有修改。
- **`scenic_v2_stepbystep` 缺少的文件**：服务器上这个目录现在没有 `scripts/config.yaml`，`scripts/05_rankings/` 里只剩 `.pyc`。所以这两部分没有收入仓库。
- **重跑脚本的来源**：`analysis_2026` 的 Step 13、14、14B、19 脚本只在 Mac 本地找到。服务器上没有找到当时实际运行的脚本副本或日志。步骤和结果目录的对应关系，是按 Mac 脚本里写的输入输出路径和服务器上的结果文件对上的。
- **下载记录**：没有找到作者对象 `GSE232863_scRNA_omics.Rds` 和 GEO metadata 文件的下载记录。
- **第一轮手动注释脚本**：Step 15.2 的手动注释脚本只在服务器 RStudio 未保存缓冲区里找到。`recovered_from_rstudio_unsaved/` 里的文件名是按内容判断后起的，几个版本之间的先后关系没有逐一核实。
- **重复副本**：同一个脚本可能在几个目录里各有一份，详见下文。

## 重复副本

- `01_shared_preprocessing/server_original/` 和 `mac_organized/` 是同一批 Step 1–12 脚本的两个版本。按 MANIFEST 备注，Mac 版是 9 月 13–14 日整理改写的，和服务器原版不完全相同。
- `02_round1_own_annotation/server_original/` 的 Step13、Step14 和 `mac_legacy_scripts/` 里的同名脚本也不完全相同。
- `90_archive/original_pipeline_archived_copies/` 的 14 个脚本与 `02_round1_own_annotation/mac_legacy_scripts/` 完全相同（md5 一致）。
- `01_shared_preprocessing/cellbender_branch/mac_organized/scripts/` 与 `05_parallel_branches/cellbender_downstream/scripts/` 内容相同。
- `05_parallel_branches/branch_c_ATAC/` 的 Step 20–22 与 `mac_legacy_scripts/` 里的同名脚本相同。
- 早期 SCENIC 的几个版本之间，以及 `author_obj_pipeline_scenic/scripts/` 和它下面的 `SCENIC_workflow/scripts/` 之间，有不少相同的文件。

保留这些副本是为了对照来源。审阅时可以用 `MANIFEST.tsv` 的 md5 列找出完全相同的文件。

## 没有收入的内容

- 数据文件：`.rds`、`.loom`、`.h5`、FASTQ、SRA、参考基因组、motif 和排序库、结果图表。
- HTML 运行手册：服务器 `workflow_singlecell/SCENIC_运行手册.html` 没有收入，只收了文本脚本和 Markdown 说明。
- 作者原始代码。
- `_raw/`：整理时从 Mac 和服务器复制过来的原始文件，不属于仓库内容。
