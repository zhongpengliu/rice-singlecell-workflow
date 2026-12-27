# 30 · 筛选网络推断用的 TF

[项目首页](../../README.md) · [模块目录](../README.md) · [处理脚本](../scripts/30_prepare_tfs.py) · [独立复检](../scripts/check_tfs.py)

## 准备输入

使用第 29 步的 `expression.loom`、第 27 步的 `gene_filter.tsv` 及同版[第 24 步 TF 覆盖表](../../02_database/docs/24_database_validation.md)。脚本从 `02_database/database_validation/tf_coverage.tsv` 读取候选，使用 `pyscenic` 环境。

先确认 Loom 基因行与第 27 步保留行完全一致。取 **PlantTFDB 名单和正式主注释表中 TF 的并集**，再与表达矩阵求交集。这样，仍能评估缺少 motif 的 PlantTFDB 因子对其他候选因子重要性的影响。缺少可用注释的 TF 无法凭这份网络通过第 32 步。

## 处理

进入含 `pixi.toml` 的项目目录。以下命令在计算节点直接执行。已有 `04_network/tfs/rice/` 时，请跳到复检或换新输出目录。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/30_prepare_tfs.py 03_expression/loom/rice/expression.loom 03_expression/gene_filter/rice/gene_filter.tsv 04_network/tfs/rice
```

## 独立复检

复检用第 17 步 `tf_mapping/planttfdb_tfs.txt` 和 `tf_genes.tsv`、第 23 步两份正式注释表独立重建集合，核对每一行和每个去留理由。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/check_tfs.py 03_expression/loom/rice/expression.loom 03_expression/gene_filter/rice/gene_filter.tsv 04_network/tfs/rice
```

## 读取结果

首先在 `04_network/tfs/rice/` 下查看 `grn_tfs.txt`。复检成功会显示 `PASS  30`。

| 文件或图名前缀 | 内容 |
| --- | --- |
| `grn_tfs.txt` | 一行一个 MSU7 基因编号，无表头，按编号排序，供第 31 步读取。 |
| `tf_selection.tsv` | 全部候选的 `is_planttfdb`、`motifs`、原表 `status`、是否在 Loom 中、`use_grn` 和 `reason`。保留原表的证据范围。 |

本批次 2,072 个候选中，421 个不在 Loom（`not_in_loom`），154 个在 Loom 但不属于上述并集（`outside_scope`）。保留 1,495 个 PlantTFDB 因子和 2 个仅从主表补入的因子，共 1,497 个。主表可注释 735 个，其中实验来源表覆盖 28 个。**不要用 735 或 28 直接替换第 31 步输入**，改变回归自变量会改变整张网络。

## 提交到 Slurm

使用 Slurm 时，以这些命令替代直接执行。按集群要求补充分区和账户，确保计算节点的 `PATH` 中有 `pixi`。资源数是本批次的申请示例。每次提交一项，查日志和作业退出状态后再提交复检。

1. 处理

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=4G --time=00:05:00 --output=04_network/30_build_%j.out --wrap='pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/30_prepare_tfs.py 03_expression/loom/rice/expression.loom 03_expression/gene_filter/rice/gene_filter.tsv 04_network/tfs/rice'
```

2. 复检

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=4G --time=00:05:00 --output=04_network/30_check_%j.out --wrap='pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/check_tfs.py 03_expression/loom/rice/expression.loom 03_expression/gene_filter/rice/gene_filter.tsv 04_network/tfs/rice'
```
