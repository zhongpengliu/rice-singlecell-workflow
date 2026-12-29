# 38 · 分解调控子活性方差

[项目首页](../../README.md) · [模块目录](../README.md) · [处理脚本](../scripts/38_variance.R) · [独立复检](../scripts/check_variance.R)

> 本批图谱的 `Rep1`、`Rep2` 在多个器官重复出现。原模型的 `replicate` 方差只反映这两个标签。解释生物学样本差异时，请看[第 58 步](../../08_sample_audit/step58/README.md)按唯一样本 ID 的复核，并区分奇异拟合和收敛警告。

## 准备输入

使用第 33 步 `auc.csv` 和第 26 步 `metacells.tsv`。器官、细胞类型和重复编号各需至少两个有效水平。使用原始 `replicate` 标签，`Unknown` 作为一个细胞类型组。

每个 regulon 独立拟合 `lme4::lmer`，采用 REML 和加性随机截距，公式为 `AUC ~ (1 | organ) + (1 | cell_group) + (1 | replicate)`，4 个本地进程。对三个随机效应和残差分别取方差占总方差的比例，不按 metacell 内细胞数加权。

## 处理

进入含 `pixi.toml` 的项目目录。以下命令在计算节点直接执行。已有 `06_downstream/variance/rice/` 时，请跳到复检或换新输出目录。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/38_variance.R 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/variance/rice
```

## 独立复检

复检逐个重新拟合模型，独立从标准差平方计算比例，复核每行的收敛和奇异标记。恒定列记 `ZERO_VARIANCE`，各比例留空值 `NA`。出现 `FAIL`（占位值 −1）或 `NONFINITE` 时复检停止，不可将其当成有效比例。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/check_variance.R 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/variance/rice
```

## 读取结果

首先在 `06_downstream/variance/rice/` 下查看 `variance.tsv`。复检成功会显示 `PASS  38`。

| 文件或图名前缀 | 内容 |
| --- | --- |
| `variance.tsv` | 列出四个分量，以及 `status`、`singular`、`converged`。`OK` 表示得到了有限比例，仍须结合后两列判读。 |
| `variance`、`replicate` | 第一张比较器官与细胞类型的比例，坐标为 0–1。第二张用百分比比较器官与重复，纵轴按实际范围展开。颜色区分正常、收敛警告和奇异拟合。 |
| `distribution` | 四个分量的经验累积分布。包含有警告的有限拟合，零边界可出现跳跃。 |

`singular=TRUE` 表示随机效应模型在边界上，`converged=FALSE` 表示需复查收敛。二者可以重合。本批次跨器官复用了 `Rep1` 和 `Rep2` 两个标签，重复效应只表达这两个标签间的变化。器官与细胞类型也可能混杂。这里不能推断因果或独立生物学重复间的方差。

## 提交到 Slurm

使用 Slurm 时，以这些命令替代直接执行。按集群要求补充分区和账户，确保计算节点的 `PATH` 中有 `pixi`。资源数是本批次的申请示例。每次提交一项，查日志和作业退出状态后再提交复检。

1. 处理

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=24G --time=02:00:00 --output=06_downstream/38_build_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/38_variance.R 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/variance/rice'
```

2. 复检

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=3 --mem=14G --time=02:00:00 --output=06_downstream/38_check_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/check_variance.R 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/variance/rice'
```
