作者 marker 来源：Wang et al., A single-cell multi-omics atlas of rice (2025)。

论文：https://www.nature.com/articles/s41586-025-09251-0

官网下载包：https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41586-025-09251-0/MediaObjects/41586_2025_9251_MOESM3_ESM.zip

Supplementary_Table_2.xlsx 从官网下载包原样提取，未修改工作簿。

- `Supplementary Table 2 (used)`：作者实际用于注释的 marker，表头为第 2 行，数据为 A3:D82。
- `Supplementary Table 2(analyzed)`：作者分析得到的差异基因结果。

Step15_Author_marker_plots.R 读取 used 页，去除文本首尾空格，在绘图时匹配原始基因 ID 或 Seurat 将下划线替换为短横线后的 ID，保留原表用于核对。

当前样本与作者器官/时期的对应关系为：

- SP 对应 Panicle (SP8)
- Spikelet_s3 对应 Panicle (SP3)
- Spikelet_s4 对应 Panicle (SP4)
- Spikelet_s6 对应 Panicle (SP6)
- Spikelet 对应 Seed

运行 Step15_1_Prepare_author_markers.R 后生成：

- author_markers_long.csv：作者 used marker 长表，同时保留原始基因名和 Seurat 基因名。
- author_markers.rds：包含 group_map、marker_table 和 markers_by_group。

例如 markers_by_group[["Root"]][["Meristem"]] 返回 Root 中 Meristem 的作者 marker。

服务器上的原始补充表路径为 table/2024-03-04957E-s3/Supplementary_Table_2.xlsx。运行 Step15_Author_marker_plots.R，查看表达图后填写输出的 cluster 注释表，再运行 Step15B_Apply_celltype_labels.R。
