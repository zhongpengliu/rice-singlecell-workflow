# 39 · 计算器官和细胞类型特异性 RSS

[项目首页](../../README.md) · [模块目录](../README.md) · [处理脚本](../scripts/39_rss.R) · [独立复检](../scripts/check_rss.R)

> 本步给出合并后的特异性排名。若要判断原榜在两份重复以及不同权重下能否保留，请看[第 59 步](../../08_sample_audit/step59/README.md)。组别缺失时须单列无法比较的条目。

## 准备输入

输入第 33 步 `auc.csv`、第 26 步 `metacells.tsv`。分别按器官和细胞类型分组。未知类型统一显示为 `Unknown`。

沿用本项目的 `RSS = 1 − JSD(p, q)`。`p` 是一个调控子在全部 metacell 上的 AUC 除以其总和，`q` 是本组的指示向量除以本组大小，Jensen–Shannon 散度以 2 为底，**不取平方根**。采用 `philentropy`，4 个本地进程。AUC 总和为零时 RSS 和排名均记 `NA`。

## 处理

进入含 `pixi.toml` 的项目目录。以下命令在计算节点直接执行。已有 `06_downstream/rss/rice/` 时，请跳到复检或换新输出目录。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/39_rss.R 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/rss/rice
```

## 独立复检

用熵定义重算每个分数，核对组内样本量、排列、未定义值、两张矩阵与长表。复检按分数表重建热图行序，并检查图件和分组页图数量。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/check_rss.R 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/rss/rice
```

## 读取结果

首先在 `06_downstream/rss/rice/` 下查看 `rss_ranks.tsv`。复检成功会显示 `PASS  39`。

| 文件或图名前缀 | 内容 |
| --- | --- |
| `rss_organ.tsv`、`rss_cell_type.tsv` | 所有集合 × 分组的 RSS。分数理论范围为 0 至 1。接近零的浮点舍入值原样保留。 |
| `rss_ranks.tsv` | 分组方式、组名、metacell 数、regulon、RSS、组内名次。分数相同时按集合名排序。 |
| `top_organ`、`top_cell_type`、`heatmap_organ`、`heatmap_cell_type` | 每组前五和所有分数均有定义的集合热图。 |
| `heatmap_organ_order.txt`、`heatmap_cell_type_order.txt` | 热图由上到下的调控子名，各自按欧氏距离和完全连接法聚类。超过 200 行隐藏图中行名时，可按此顺序定位。 |
| `rank_organ.pdf`、`rank_cell_type.pdf` | 每组一页，右侧是前五名。纵轴从零附近起，按各组实际范围缩放。跨页比较请读取分数。对应目录提供按页码编号的 PNG。 |

分数越大，调控子活性分布越接近在该组内均匀分布。稀有组会受少数 metacell 影响，请结合 `n_metacells` 和平均 AUC 阅读。前五是显示规则，不是显著性阈值。

## 提交到 Slurm

使用 Slurm 时，以这些命令替代直接执行。按集群要求补充分区和账户，确保计算节点的 `PATH` 中有 `pixi`。资源数是本批次的申请示例。每次提交一项，查日志和作业退出状态后再提交复检。

1. 处理

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=16G --time=01:00:00 --output=06_downstream/39_build_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/39_rss.R 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/rss/rice'
```

2. 复检

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=10G --time=01:00:00 --output=06_downstream/39_check_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/check_rss.R 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/rss/rice'
```
