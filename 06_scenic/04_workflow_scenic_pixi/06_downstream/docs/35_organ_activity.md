# 35 · 比较各器官的调控子活性

[项目首页](../../README.md) · [模块目录](../README.md) · [处理脚本](../scripts/35_organ_activity.R) · [独立复检](../scripts/check_organ_activity.R)

## 准备输入

输入第 33 步 `auc.csv` 和第 26 步 `metacells.tsv`。步骤 35–41 使用 `r` 环境。按 `metacell_id` 对齐，标签不从编号猜测。

每个 metacell 等权，分别求各器官的 AUC 均值。按器官均值的样本标准差降序、集合名升序排列，排除标准差为零的行后，前 30 个画热图，前 6 个画箱线图。标准化热图的每一行在器官间中心化并除以样本标准差。

## 处理

进入含 `pixi.toml` 的项目目录。以下命令在计算节点直接执行。已有 `06_downstream/organ_activity/rice/` 时，请跳到复检或换新输出目录。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/35_organ_activity.R 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/organ_activity/rice
```

## 独立复检

按组求和再除以样本量，核对全部均值、入图名单和行标准化分数，确认三组图文件可识别。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/check_organ_activity.R 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/organ_activity/rice
```

## 读取结果

首先在 `06_downstream/organ_activity/rice/` 下查看 `organ_mean.tsv`。复检成功会显示 `PASS  35`。

| 文件或图名前缀 | 内容 |
| --- | --- |
| `organ_counts.tsv`、`organ_mean.tsv` | 每个器官的 metacell 数量和所有调控子均值。均值表按 regulon × 器官排列。 |
| `top_z.tsv` | 有器官间变化且入图的集合，按热图顺序排列。 |
| `organ_mean`、`organ_z`、`organ_boxplots` | 分别展示入选集合的均值、行 Z 分数和组内分布。各图均输出 PDF 和 PNG。 |

样本量不均衡时先查看分组数量。热图的前 30 个只是展示选择，不能据此判断器官差异显著。Z 分数适合比较同一行在不同器官中的相对变化。

## 提交到 Slurm

使用 Slurm 时，以这些命令替代直接执行。按集群要求补充分区和账户，确保计算节点的 `PATH` 中有 `pixi`。资源数是本批次的申请示例。每次提交一项，查日志和作业退出状态后再提交复检。

1. 处理

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=8G --time=00:20:00 --output=06_downstream/35_build_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/35_organ_activity.R 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/organ_activity/rice'
```

2. 复检

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=6G --time=00:15:00 --output=06_downstream/35_check_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/check_organ_activity.R 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/organ_activity/rice'
```
