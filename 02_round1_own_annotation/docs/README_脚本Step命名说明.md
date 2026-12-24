> 文件已按流程归类。请先阅读 [分类总说明](../../README_分类说明.md)。本文中未带目录的脚本名，请到同流程的 `scripts/` 或 `legacy_scripts/` 查找；服务器输入和结果路径保持原样。

# 我的分析脚本：Step 命名说明

分析脚本的文件名统一使用 `Step + 步骤数字 + 原有名称`。同一步骤可以有多个脚本，辅助脚本沿用所属步骤的编号。

已有完整 Step 文件名和头部标题的脚本保留原标识。作者原始 `01.…` 到 `16.…` 的文件名、标题和内容保持原样；`bak/` 中的历史备份也保留原名。

## 本次补齐的文件名

```text
08_sra_to_fastq.sh                 → Step08_sra_to_fastq.sh
08_sra_to_fastq.slurm              → Step08_sra_to_fastq.slurm
09_make_libraries_csv.py           → Step09_make_libraries_csv.py
10_cellranger_arc_all.slurm        → Step10_cellranger_arc_all.slurm
11_check_cellranger_arc_results.py → Step11_check_cellranger_arc_results.py
12_cellbender_cpu.slurm            → Step12_cellbender_cpu.slurm
12_collect_cellranger_arc_QC.py    → Step12_collect_cellranger_arc_QC.py
install_cellbender_cpu.sh          → Step12_install_cellbender_cpu.sh
Check_LOC_Os04g41640_across_steps.R → Step13_Check_LOC_Os04g41640_across_steps.R
```

同时补齐了 CellBender 计算、环境安装、marker 追踪和双胞总表汇总脚本的头部 Step 标题。

## 按步骤查找脚本

- Step 1–7：`Step01_07_make_metadata.py`，整理样本 metadata。
- Step 8：`Step08_sra_to_fastq.sh`，转换 FASTQ；`Step08_sra_to_fastq.slurm`，提交转换任务。
- Step 9：`Step09_make_libraries_csv.py`，生成 ARC 文库 CSV。
- Step 10：`Step10_cellranger_arc_all.slurm`，批量运行 ARC。
- Step 11：`Step11_check_cellranger_arc_results.py`，检查 ARC 关键结果。
- Step 12：`Step12_collect_cellranger_arc_QC.py`，汇总 ARC QC 指标；`Step12_install_cellbender_cpu.sh`，安装 CellBender 环境；`Step12_cellbender_cpu.slurm`，运行背景 RNA 去除。
- Step 13：`Step13_QC_DoubletFinder_original.R` 和 `Step13_QC_DoubletFinder_cellbender.R`，分别使用两种输入完成 QC 和去双胞；`Step13_doublet_summary_from_csv.R`，补双胞总表；`Step13_Check_LOC_Os04g41640_across_steps.R`，追踪缺失 marker。
- Step 14：`Step14_Merge_replicates_by_tissue_parallel.R`，合并同组重复并聚类；`Step14B_Check_replicate_consistency.R`，检查重复一致性。
- Step 15：`Step15_1_Prepare_author_markers.R`，准备作者 marker；`Step15_Author_marker_plots.R`，绘图并保存手动注释；`Step15B_Apply_celltype_labels.R`，另一种从注释表写入标签的辅助脚本。
- Step 16：`Step16_Annotation_quality_control.R`，检查注释质量。
- Step 17：`Step17_Leaf_Flag_author_style_comparison.R`，作者式 Leaf 与 Flag leaf 联合比较。
- Step 18：`Step18_Leaf_Flag_AggregateExpression_DESeq2.R`，pseudobulk 差异分析。
- Step 19：`Step19_hdWGCNA_8_organs.R`，八器官共表达网络。
- Step 20：`Step20_ATAC_QC_WNN_8_organs.R`，ATAC QC 和联合空间。
- Step 21：`Step21_ATAC_author_motifs.R`，peaks、motif 和 chromVAR 分析。
- Step 22：`Step22_Global_WNN_and_peak_gene.R`，联合图谱和 peak–gene 分析。

## 调用方式

运行时使用新文件名。例如：

```bash
python3 Step09_make_libraries_csv.py
sbatch Step10_cellranger_arc_all.slurm
python3 Step11_check_cellranger_arc_results.py
python3 Step12_collect_cellranger_arc_QC.py
```

Step 8 的 Slurm 脚本已经同步调用 `Step08_sra_to_fastq.sh`。相关 README 和技术路线图中的正式脚本引用也已更新。

本次修改保存在当前电脑的项目目录。Linux 服务器上的文件名没有自动改变，上传后应使用对应的新文件名提交任务。

本次只整理文件名、头部标题及引用，没有改变分析参数，也没有重新运行分析流程。`docs/build_technical_guide.py` 属于全流程文档构建工具，保留工具名称。
