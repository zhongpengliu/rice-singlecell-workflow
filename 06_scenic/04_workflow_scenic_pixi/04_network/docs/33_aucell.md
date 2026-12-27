# 33 · 计算 metacell 调控子活性

[项目首页](../../README.md) · [模块目录](../README.md) · [处理脚本](../scripts/33_score_aucell.py) · [独立复检](../scripts/check_aucell.py)

## 准备输入

使用第 29 步 Loom 与第 32 步复检通过的 `ctx_main.tsv`。保留三行表头和原始 `Context`、`TargetGenes` 字段。使用 `pyscenic` 环境。

[读取脚本](../scripts/read_regulons.py) 将合法的正调控记录按字面量解析，再交给原版 `df2regulons` 合并。对每个 metacell 的全部基因按表达量排序，种子 42 控制并列次序。`auc_threshold=0.05`，基因等权，`normalize=False`。包括小集合，**不先读第 34 步的 GMT**。`--workers 8` 控制计算进程数。

## 处理

进入含 `pixi.toml` 的项目目录。以下命令在计算节点直接执行。已有 `04_network/aucell/rice/` 时，请跳到复检或换新输出目录。

```bash
pixi run --locked --no-install --offline -e pyscenic python -E -s -B 04_network/scripts/33_score_aucell.py 03_expression/loom/rice/expression.loom 04_network/ctx/rice/ctx_main.tsv 04_network/aucell/rice --workers 8
```

## 独立复检

独立脚本从 ctx 重建各 TF 的成员并集。用 NumPy 分块重新排表达名次并积分，每个分数与输出比较，最大绝对误差不得超过 1e−12。若 `L = round(0.05 × 基因数)`，排名从 0 开始，单个成员贡献为 `max(L − 1 − 排名, 0)`，最后除以 `L × 成员数`。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/check_aucell.py 03_expression/loom/rice/expression.loom 04_network/ctx/rice/ctx_main.tsv 04_network/aucell/rice
```

## 读取结果

首先在 `04_network/aucell/rice/` 下查看 `auc.csv`。复检成功会显示 `PASS  33`。

| 文件或图名前缀 | 内容 |
| --- | --- |
| `auc.csv` | 首列 `Cell` 为 metacell 编号，顺序同 Loom。其余列名为 `TF(+)`，每项为一个集合在该 metacell 的 AUC。 |

分数表示集合成员在高表达基因中的富集。零分并不说明 TF 蛋白不活跃。先确认基因标识一致、候选集合完整、表达覆盖足够。分析单位是 metacell，未把分数投回每个原始细胞。

[从模拟 ctx 开始练习下游](../../05_tests/README.md#练习-aucell-和下游分析)。

## 提交到 Slurm

使用 Slurm 时，以这些命令替代直接执行。按集群要求补充分区和账户，确保计算节点的 `PATH` 中有 `pixi`。资源数是本批次的申请示例。每次提交一项，查日志和作业退出状态后再提交复检。

1. 处理

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=10 --mem=48G --time=01:00:00 --output=04_network/33_build_%j.out --wrap='pixi run --locked --no-install --offline -e pyscenic python -E -s -B 04_network/scripts/33_score_aucell.py 03_expression/loom/rice/expression.loom 04_network/ctx/rice/ctx_main.tsv 04_network/aucell/rice --workers 8'
```

2. 复检

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=3 --mem=12G --time=01:00:00 --output=04_network/33_check_%j.out --wrap='pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/check_aucell.py 03_expression/loom/rice/expression.loom 04_network/ctx/rice/ctx_main.tsv 04_network/aucell/rice'
```
