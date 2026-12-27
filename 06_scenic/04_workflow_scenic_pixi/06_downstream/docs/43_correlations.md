# 43 · 扫描 TF–靶基因表达相关性

[项目首页](../../README.md) · [模块目录](../README.md) · [处理脚本](../scripts/43_correlations.R) · [独立复检](../scripts/check_correlations.py)

## 准备输入

使用第 29 步 Loom、第 33 步 `auc.csv`、第 26 步 `metacells.tsv` 和第 42 步 `tf_target.tsv`。先用 `r` 处理，再用 `pyscenic` 复检。

从 Loom 按 `Gene` 读取两个基因的 `log1p(CP10K)`，跨所有 metacell 计算 Pearson 和 Spearman 相关，采用双侧检验，Spearman 使用近似 P 值。4 个本地进程。少于 10 个 metacell 或任一表达向量恒定时该行相关性记 `NA`。

AUCell 在这里仅用于识别活性恒定的调控子。**相关的两个变量是两个基因的表达量。** 不从旧分析复制待排除的 TF 名单。

## 处理

进入含 `pixi.toml` 的项目目录。以下命令在计算节点直接执行。已有 `06_downstream/correlations/rice/` 时，请跳到复检或换新输出目录。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/43_correlations.R 03_expression/loom/rice/expression.loom 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/importance/rice/tf_target.tsv 06_downstream/correlations/rice
```

## 独立复检

独立读 Loom 原值，用 NumPy 中心化乘积和 SciPy 并列秩、t 分布分块复算所有行，对照候选名单和排序。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 06_downstream/scripts/check_correlations.py 03_expression/loom/rice/expression.loom 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/importance/rice/tf_target.tsv 06_downstream/correlations/rice
```

## 读取结果

首先在 `06_downstream/correlations/rice/` 下查看 `correlations.tsv`。复检成功会显示 `PASS  43`。

| 文件或图名前缀 | 内容 |
| --- | --- |
| `correlations.tsv` | 完整配对和原证据，追加 `constant_activity`、样本量、两个检出数、两个均值、两种相关系数及各自名义 P 值。 |
| `ranked.tsv` | 仅保留非自身项、所属集合活性非恒定、两种相关均可计算的配对。按 Pearson 降序，再按 TF、target 升序。 |

metacell 共享生物学样本，且同一份数据已用于选边。名义 P 值未做多重比较校正或样本层面建模，不能按它宣称独立验证。器官混合还可能产生相关方向逆转，建议用第 44 步检查分组结果。

## 提交到 Slurm

使用 Slurm 时，以这些命令替代直接执行。按集群要求补充分区和账户，确保计算节点的 `PATH` 中有 `pixi`。资源数是本批次的申请示例。每次提交一项，查日志和作业退出状态后再提交复检。

1. 处理

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=32G --time=02:00:00 --output=06_downstream/43_build_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/43_correlations.R 03_expression/loom/rice/expression.loom 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/importance/rice/tf_target.tsv 06_downstream/correlations/rice'
```

2. 复检

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=16G --time=02:00:00 --output=06_downstream/43_check_%j.out --wrap='pixi run --locked --no-install --offline -e pyscenic python -I -B 06_downstream/scripts/check_correlations.py 03_expression/loom/rice/expression.loom 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/importance/rice/tf_target.tsv 06_downstream/correlations/rice'
```
