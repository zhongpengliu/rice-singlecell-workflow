# 44 · 按器官查询一对基因

[项目首页](../../README.md) · [模块目录](../README.md) · [处理脚本](../scripts/44_pair.R) · [独立复检](../scripts/check_pair.py)

## 准备输入

给出第 29 步 Loom、第 26 步 `metacells.tsv`、第 42 步 `tf_target.tsv`、TF 基因号、目标基因号和一个新输出目录。两个基因须不同且都在本次 Loom 中。使用 MSU7 的 `LOC_Os` 编号。

脚本分别对所有 metacell 和每个器官计算两种表达相关性，样本量少于 3 或表达恒定会标明原因。保留查询顺序，成员身份依赖指定方向的 TF–target 配对。即使这对基因未入选调控子，也可查看表达数据。

下方是沿用早期分析的两个查询示例。**不能从示例编号推断本次网络中一定存在这条边。** 查询自己的候选时，从第 43 步 `ranked.tsv` 取确切编号，同时更改处理、复检命令中的两个基因和目录。

## 处理

进入含 `pixi.toml` 的项目目录。以下命令在计算节点直接执行。已有 `06_downstream/pair/rice_example1/` 时，请跳到复检或换新输出目录。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/44_pair.R 03_expression/loom/rice/expression.loom 03_expression/metacells/rice/metacells.tsv 06_downstream/importance/rice/tf_target.tsv LOC_Os03g60080 LOC_Os07g46670 06_downstream/pair/rice_example1
```

## 独立复检

Python 直接取 Loom 中两条基因的原始行，核对所有点、器官、集合身份、权重、样本量、检出、均值和相关统计。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 06_downstream/scripts/check_pair.py 03_expression/loom/rice/expression.loom 03_expression/metacells/rice/metacells.tsv 06_downstream/importance/rice/tf_target.tsv LOC_Os03g60080 LOC_Os07g46670 06_downstream/pair/rice_example1
```

## 第二个示例

使用另一对基因并写入独立目录。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/44_pair.R 03_expression/loom/rice/expression.loom 03_expression/metacells/rice/metacells.tsv 06_downstream/importance/rice/tf_target.tsv LOC_Os08g38220 LOC_Os06g04230 06_downstream/pair/rice_example2
```

复检第二次查询。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 06_downstream/scripts/check_pair.py 03_expression/loom/rice/expression.loom 03_expression/metacells/rice/metacells.tsv 06_downstream/importance/rice/tf_target.tsv LOC_Os08g38220 LOC_Os06g04230 06_downstream/pair/rice_example2
```

## 读取结果

首先在 `06_downstream/pair/rice_example1/` 下查看 `by_organ.tsv`。复检成功会显示 `PASS  44`。

| 文件或图名前缀 | 内容 |
| --- | --- |
| `by_organ.tsv` | `Overall` 为整体，其他行为各器官。`in_regulon` 由本次第 42 步完整配对表决定，未入选时重要性为 `NA`。`TOO_FEW` 和 `ZERO_VARIANCE` 表示无法计算相关。 |
| `points.tsv` | 每个 metacell 的编号、器官及两个基因的表达。 |
| `overall` 和 `by_organ` | 同一批点的整体散点图与器官分面图，均为 PDF 和 PNG。 |

把各器官的相关方向、检出数和整体结果放在一起看。`in_regulon=TRUE` 表示这一批的预测成员关系。相关性和 motif 富集都不能单独证明直接结合或调控。本步结束后停止。

## 提交到 Slurm

使用 Slurm 时，以这些命令替代直接执行。按集群要求补充分区和账户，确保计算节点的 `PATH` 中有 `pixi`。资源数是本批次的申请示例。每次提交一项，查日志和作业退出状态后再提交复检。

1. 第一个示例处理

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=8G --time=00:20:00 --output=06_downstream/44_build_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/44_pair.R 03_expression/loom/rice/expression.loom 03_expression/metacells/rice/metacells.tsv 06_downstream/importance/rice/tf_target.tsv LOC_Os03g60080 LOC_Os07g46670 06_downstream/pair/rice_example1'
```

2. 第一个示例复检

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=6G --time=00:15:00 --output=06_downstream/44_check_%j.out --wrap='pixi run --locked --no-install --offline -e pyscenic python -I -B 06_downstream/scripts/check_pair.py 03_expression/loom/rice/expression.loom 03_expression/metacells/rice/metacells.tsv 06_downstream/importance/rice/tf_target.tsv LOC_Os03g60080 LOC_Os07g46670 06_downstream/pair/rice_example1'
```

3. 第二个示例处理

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=8G --time=00:20:00 --output=06_downstream/44_buildb_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/44_pair.R 03_expression/loom/rice/expression.loom 03_expression/metacells/rice/metacells.tsv 06_downstream/importance/rice/tf_target.tsv LOC_Os08g38220 LOC_Os06g04230 06_downstream/pair/rice_example2'
```

4. 第二个示例复检

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=6G --time=00:15:00 --output=06_downstream/44_checkb_%j.out --wrap='pixi run --locked --no-install --offline -e pyscenic python -I -B 06_downstream/scripts/check_pair.py 03_expression/loom/rice/expression.loom 03_expression/metacells/rice/metacells.tsv 06_downstream/importance/rice/tf_target.tsv LOC_Os08g38220 LOC_Os06g04230 06_downstream/pair/rice_example2'
```
