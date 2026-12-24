# 水稻单细胞多组学分析代码

代码已按流程分开整理，完整入口见 [代码分类说明](rice_analysis_2026/README_分类说明.md)。

- [自主分析流程](rice_analysis_2026/original_pipeline/)：你自己的 ARC 数据 QC、聚类、注释和下游分析。
- [CellBender 流程](rice_analysis_2026/cellbender_pipeline/)：去背景、恢复辅助代码及对应的下游脚本。
- [作者 obj 流程](rice_analysis_2026/author_obj_pipeline/)：作者对象分析、作者条形码和注释的提取与匹配。
- [共用前处理](rice_analysis_2026/shared_preprocessing/)：下载、FASTQ、Cell Ranger ARC、QC 汇总和 marker 整理。
- [作者原始代码及 README](author_original_code/)：作者文件原样保留。

当前选定的读取脚本为 [Step13_Read_ARC_raw_with_author_annotations.R](rice_analysis_2026/author_obj_pipeline/scripts/Step13_Read_ARC_raw_with_author_annotations.R)，保留作者细胞并写入作者注释。

之后运行 [Step14_Merge_replicates_SCT_author_annotations_v5.R](rice_analysis_2026/author_obj_pipeline/scripts/Step14_Merge_replicates_SCT_author_annotations_v5.R)，合并同器官的重复并重新降维，见 [Step14说明](rice_analysis_2026/author_obj_pipeline/docs/README_Step14_合并重复与作者注释.md)。

随后运行 [Step14B_Check_replicate_consistency_author_annotations_v5.R](rice_analysis_2026/author_obj_pipeline/scripts/Step14B_Check_replicate_consistency_author_annotations_v5.R)，检查两个重复的UMI/基因数、Pearson相关性和作者细胞类型比例。

下游共表达网络入口为 [Step19_hdWGCNA_ARC_raw_author_annotations.R](rice_analysis_2026/author_obj_pipeline/scripts/Step19_hdWGCNA_ARC_raw_author_annotations.R)，使用自己的表达数据及作者注释，见 [Step19说明](rice_analysis_2026/author_obj_pipeline/docs/README_Step19_ARC_raw与作者注释_hdWGCNA.md)。

输入数据和已有分析结果未移动。各文件的旧、新位置见 [迁移记录](rice_analysis_2026/文件分类迁移记录.csv)。
