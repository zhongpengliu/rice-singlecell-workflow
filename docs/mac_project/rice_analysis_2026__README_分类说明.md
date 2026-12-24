# 分析代码分类说明

代码按照数据来源和处理方式分开存放。文件名和分析参数保留，输入数据、RDS 和结果目录没有移动。

## 1. 自主分析流程：original_pipeline

这里的“原始”指你自己从 ARC 数据进行 QC、双细胞识别、聚类和注释的流程。

- [scripts](original_pipeline/scripts/)：本轮 Seurat v5 脚本，包括 [Step13_QC_DoubletFinder_v5.R](original_pipeline/scripts/Step13_QC_DoubletFinder_v5.R)、Step14、Step14B、Step14C 和 Step15 候选注释。
- [legacy_scripts](original_pipeline/legacy_scripts/)：较早的自编 Step13–22 脚本，包括手动注释、差异分析、hdWGCNA 和 ATAC 分析。
- [archived_copies](original_pipeline/archived_copies/)：此前 reference_scripts 中的历史副本，仅供对照。
- [docs](original_pipeline/docs/)：该流程的使用说明。

使用作者 marker 进行人工或候选注释，仍属于自主分析；这类脚本没有直接继承作者保留的细胞和最终注释。

## 2. CellBender 流程：cellbender_pipeline

- [scripts](cellbender_pipeline/scripts/)：CellBender 批处理、环境安装、恢复与修补辅助脚本，以及读取去背景矩阵的 Seurat v5 Step13–15。
- [legacy_scripts](cellbender_pipeline/legacy_scripts/)：早期 CellBender 批处理和 QC 版本。
- [backups](cellbender_pipeline/backups/) 与 [archived_copies](cellbender_pipeline/archived_copies/)：历史备份。
- [support](cellbender_pipeline/support/)：原有恢复 ZIP 包。包内文件作为历史资料保留。
- [docs](cellbender_pipeline/docs/)：CellBender 输入输出、恢复和下游衔接说明。

入口为 [Step12_CellBender_CPU.slurm](cellbender_pipeline/scripts/Step12_CellBender_CPU.slurm)。去背景后的自主 QC 入口为 [Step13_QC_DoubletFinder_CellBender_v5.R](cellbender_pipeline/scripts/Step13_QC_DoubletFinder_CellBender_v5.R)。

## 3. 作者 obj 流程：author_obj_pipeline

这里保存直接读取作者公开对象，或者提取作者细胞条形码、组织和细胞类型注释后处理你自己的矩阵的代码。

- [scripts](author_obj_pipeline/scripts/)：作者信息提取、条形码匹配检查、作者细胞数和 QC 指标统计，以及作者对象 hdWGCNA。
- [docs](author_obj_pipeline/docs/)：作者对象 hdWGCNA 说明。

**你当前选择的入口是 [Step13_Read_ARC_raw_with_author_annotations.R](author_obj_pipeline/scripts/Step13_Read_ARC_raw_with_author_annotations.R)**：读取 ARC raw 矩阵，按照作者条形码匹配保留细胞，并添加作者细胞类型和聚类注释。任一样本未达到100%匹配时停止并输出缺失名单。见 [raw版说明](author_obj_pipeline/docs/README_Step13_ARC_raw_作者细胞与注释.md)。此前的 filtered 版本保留供对照。

Step13完成后运行 [Step14_Merge_replicates_SCT_author_annotations_v5.R](author_obj_pipeline/scripts/Step14_Merge_replicates_SCT_author_annotations_v5.R)，将16个样本合并为8个器官对象，重新建立SCT、PCA、UMAP和候选聚类，并保留作者注释。见 [Step14说明](author_obj_pipeline/docs/README_Step14_合并重复与作者注释.md)。

Step14完成后运行 [Step14B_Check_replicate_consistency_author_annotations_v5.R](author_obj_pipeline/scripts/Step14B_Check_replicate_consistency_author_annotations_v5.R)，检查重复之间的RNA UMI/基因数分布、pseudobulk Pearson相关性和作者细胞类型比例，见 [Step14B说明](author_obj_pipeline/docs/README_Step14B_作者注释流程重复一致性.md)。

检查后运行 [Step19_hdWGCNA_ARC_raw_author_annotations.R](author_obj_pipeline/scripts/Step19_hdWGCNA_ARC_raw_author_annotations.R)，使用自己的ARC RNA counts与作者注释构建8器官全局网络，保存表达矩阵、模块和核心基因，见 [Step19说明](author_obj_pipeline/docs/README_Step19_ARC_raw与作者注释_hdWGCNA.md)。

[Step13_Read_CellBender_with_author_annotations.R](author_obj_pipeline/scripts/Step13_Read_CellBender_with_author_annotations.R) 同样依赖作者细胞白名单，因此归入本目录。它是另一条输入路线，不是当前选定的 ARC raw 入口。

[Step19_hdWGCNA_Author_obj.R](author_obj_pipeline/scripts/Step19_hdWGCNA_Author_obj.R) 直接分析作者公开的 RDS，不依赖你自己的 Step13–15 结果。

## 4. 共用前处理：shared_preprocessing

- [scripts](shared_preprocessing/scripts/)：Step01–12 的下载、FASTQ 转换、ARC 文库准备、ARC 运行和 QC 汇总，以及 [Step15_1_Prepare_author_markers.R](shared_preprocessing/scripts/Step15_1_Prepare_author_markers.R)。
- [backups](shared_preprocessing/backups/)：早期原始备份。
- [archived_copies](shared_preprocessing/archived_copies/)：marker 整理脚本的历史副本。
- [docs](shared_preprocessing/docs/)：各步骤中文说明。

Step15.1 整理的作者 marker 可以供自主分析和 CellBender 流程共同使用。

## 5. 作者原始代码

[author_original_code](../author_original_code/) 保存作者提供的 00–16 文件及原始 README。作者的文件名、标题和内容均原样保留。

根目录中的 `data/`、`img/`、论文 PDF、补充表格、`docs/` 及已有结果继续保留。`rstudio_hpc/` 保存 RStudio 服务辅助脚本，与三条分析路线分开。

## 使用与追溯

各路线的 `scripts/` 是本轮入口；`legacy_scripts/` 是早期版本；`archived_copies/` 和 `backups/` 仅供对照。不要将三条路线的中间 RDS 混用，每个脚本仍读取其原来指定的输入和结果路径。

这些移动发生在本地电脑。上传到服务器时保留 `rice_analysis_2026/` 下的分类目录结构，再按照对应 README 运行。例如当前入口：

```bash
Rscript /public/home/liuzhongpeng/rice_singlecell_atlas/rice_analysis_2026/author_obj_pipeline/scripts/Step13_Read_ARC_raw_with_author_annotations.R
```

Step08 的 Slurm 已同步改为调用共用前处理目录中的 FASTQ 转换脚本。其余分析脚本的内容未改变。

[文件分类迁移记录.csv](文件分类迁移记录.csv) 记录每个文件的旧路径、新路径、分类和移动前后的 SHA256。[历史副本哈希记录](archives/reference_scripts_source_sha256.tsv) 保留此前 reference_scripts 的原始校验记录。
