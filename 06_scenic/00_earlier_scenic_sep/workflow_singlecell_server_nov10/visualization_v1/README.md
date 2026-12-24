# SCENIC 器官层面可视化（独立版本）

这套代码只读取已有的 AUCell、metadata 和 regulon 汇总。分析单位是 **metacell**；目前没有足够的成员信息将它们准确分配为细胞类型或生物学样本。

## 输入从哪里来

- `06_metacells/00-1.mc.metadata.csv`：metacell ID、组成细胞数；器官按前序脚本的 `器官.METACELL_编号` 命名恢复。
- `10_aucell/03_metacells_regulon_AUC.csv`：每个 metacell × 每个 regulon 的活性。
- `11_summary/04_regulon_summary.tsv` 和 `04_regulon_TF_target_pairs.tsv`：ctx 筛选后的 regulon 和基因集合。

确切路径在本目录 `config.yaml`。ctx 输出多层表头，不能直接当普通 TF–target 表读入本绘图脚本；先使用正式流程的 `11_summary` 汇总。

## 第一步：器官活性图

```bash
/public/home/liuzhongpeng/.local/share/mamba/envs/singlecell/bin/Rscript \
  /public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/visualization_v1/01_plot_organ_activity.R \
  /public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/visualization_v1/config.yaml
```

脚本结束后停止。查看 `outputs.activity` 下的三类图，每类同时输出 PDF 和 PNG：

1. `01_organ_mean_AUC`：每个器官中，metacell 等权平均的 AUC；主要比较同一 regulon 在不同器官的活性。
2. `02_organ_activity_Zscore`：将每一行的八器官平均 AUC 减去行均值，再除以行标准差；突出该 regulon 相对偏向哪个器官。它不是原始 AUC。
3. `03_regulon_AUC_boxplots`：逐 metacell 展示 AUC 分布；箱线图面板可有不同纵轴范围，请看各面板刻度。

默认热图展示器官平均 AUC 标准差最大的 30 个 regulon，箱线图展示前 6 个。这是探索性选图规则，不是差异显著性筛选；所有 regulon 的器官均值仍写入 `organ_mean_AUC.csv`。

每个 metacell 等权，没有按组成细胞数加权；结果并非原始单细胞活性的总体均值。不同器官 metacell 数见 `organ_metacell_counts.csv`。当前不把 metacell 当作生物学重复计算 P 值。

AUCell 的评分反映基因集合在表达排名前部的富集程度，方法说明见 [AUCell 官方教程](https://bioconductor.org/packages/release/bioc/vignettes/AUCell/inst/doc/AUCell.html)。

## 第二步：TF—靶基因网络

```bash
/public/home/liuzhongpeng/.local/share/mamba/envs/singlecell/bin/Rscript \
  /public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/visualization_v1/02_plot_TF_network.R \
  /public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/visualization_v1/config.yaml
```

这一步独立读取汇总表，不要求第一步已运行。默认选择靶基因数最多的 regulon 展示结构，**不表示它最重要或最活跃**。可将 `parameters.network_regulon` 改为汇总表中的完整 regulon 名称（保留正/负号）。

橙色节点为 TF，蓝色节点为靶基因；所有边等宽，未绘制调控强度。若 TF 自身出现在集合中，成员表仍保留它，图上不将其画为自调控证据。

靶基因超过 50 个时隐藏靶基因文字，仍保留全部节点和边。使用 `plotted_TF_target_edges.tsv` 查看名称，或用 Cytoscape 打开 `TF_target_network.graphml`。不要将 ctx 支持的候选关系表述为已经完成实验验证。

## 执行规则

- 两个脚本分别运行，不串联、不提交上游计算。
- 输出目录存在时停止。更换图中 TF 或参数后，给对应输出指定新目录，不覆盖旧图。
- 不需要重新标准化 AUCell AUC；行 Z-score 只用于热图显示。
- 依赖 R 包：`yaml`、`ggplot2`、`pheatmap`、`igraph`。不自动安装或升级环境。
- 当前新流程的 ctx 作业为 `77179`。实际图必须待 ctx / AUCell / 汇总完成后生成，不能用测试数据替代真实结果。
