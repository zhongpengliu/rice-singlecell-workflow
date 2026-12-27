# 32 · 用修正后的 ctx 筛选候选靶基因

[项目首页](../../README.md) · [模块目录](../README.md) · [处理脚本](../scripts/run_ctx.py) · [独立复检](../scripts/check_ctx.py)

## 准备输入

使用完整 `adjacencies.tsv`、第 29 步的同批 Loom 及[第 23 步正式库](../../02_database/docs/23_cistarget.md#读取结果)。主表和实验来源表都使用 `02_database/cistarget_filtered/` 中的 1,330 个可变 motif × 55,986 个 MSU7 基因排名库。

**通过 `run_ctx.py` 调用。** 本步沿用[第 24 步的行序修正](../../02_database/docs/24_database_validation.md#原版与修正模式)。在临时副本内对 TF–motif 注释去重后恢复原行序，再选择峰值曲线和基因排名。导入路径核对失败或版本不符会停止。Pixi 内原版 0.12.1 保持不变，直接执行 `pyscenic ctx` 不会加载这项修正。

沿用 `dask_multiprocessing`、`rank_threshold=5000`、`auc_threshold=0.05`、`nes_threshold=3.0`、`min_genes=20`，只取正相关模块。`--workers` 指本节点的并行度。主表含实验、推断和转移配对。

## 处理

进入含 `pixi.toml` 的项目目录。以下命令在计算节点直接执行。已有 `04_network/ctx/rice/` 时，请跳到复检或换新输出目录。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/run_ctx.py 04_network/grn/rice/adjacencies.tsv 03_expression/loom/rice/expression.loom main 04_network/ctx/rice --workers 16
```

## 独立复检

原版仅用于读取表格和重建候选模块。独立复检直接读取排名库和注释表，按库内 motif 行号重算富集、恢复曲线峰值以及每个靶基因的次序与权重。须看到 `PASS  ctx  main` 或 `PASS  ctx  experimental`。空结果会触发停止。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/check_ctx.py 04_network/grn/rice/adjacencies.tsv 03_expression/loom/rice/expression.loom main 04_network/ctx/rice
```

## 实验来源表

如需比较 TF–motif 证据范围，使用同一个完整 GRN 和 Loom，单独执行下列处理和复检。主流程的第 33 步继续使用 `ctx_main.tsv`。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/run_ctx.py 04_network/grn/rice/adjacencies.tsv 03_expression/loom/rice/expression.loom experimental 04_network/ctx/rice_experimental --workers 16
```

仅在上条完成后，核验实验来源表的结果。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/check_ctx.py 04_network/grn/rice/adjacencies.tsv 03_expression/loom/rice/expression.loom experimental 04_network/ctx/rice_experimental
```

## 追溯实验来源配对

已有通过复检的主表时，可以运行[实验来源补充复检](../scripts/check_experimental_support.py)。它重新从完整网络生成模块，用同一套 1,330 个 motif 计算归一化富集分数（NES），再核对实验来源的 55 个 TF–motif 配对。无需先生成实验来源表。不要只用 28 个实验来源 TF 的边构建模块，否则分位数和成员会变。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/check_experimental_support.py 04_network/grn/rice/adjacencies.tsv 03_expression/loom/rice/expression.loom 04_network/ctx/rice/ctx_main.tsv
```

脚本仅在终端打印表格和复检结论。表内每个配对一行，含 `grade`、DNA 或实验背景 `basis`、该 TF 的模块数 `n_modules`、可计分模块数 `n_scored`、最高 `best_nes` 以及达标模块数 `n_hits`。下方的 Slurm 命令把表格和诊断消息分别写入带作业号的文件。

| `status` | 含义 |
| --- | --- |
| `NO_EXPRESSION_ROW` | 表达矩阵中找不到这个 TF |
| `NO_GRN_EDGE` | 候选边表没有以此 TF 为起点的边 |
| `NO_MODULE` | 没有满足本步要求的正相关候选模块 |
| `NO_SCORE` | 有模块，但因编号覆盖不足或 AUC 无变异，未得到可比的 NES |
| `BELOW_NES` | 计分后所有模块的 NES 都小于 3 |
| `ENRICHED` | 至少一个模块 NES 达到 3，配对及分数与主表一致 |

本批次 28 个 TF 的 55 个配对均有可计分模块。54 个配对的最高 NES 小于 3，另一个通过阈值。模拟测试中故意移走一行，脚本能指出缺失记录对应的 TF 与 motif。

未入选只能说明本次数据和参数未提供相应的富集支持。实验来源只描述 TF 与 motif 的证据，不能直接当作 TF 与水稻靶基因结合的证据。

## 读取结果

首先在 `04_network/ctx/rice/` 下查看 `ctx_main.tsv`。

| 文件或图名前缀 | 内容 |
| --- | --- |
| `ctx_main.tsv` | 三行表头。每行是一项 TF–motif 在某一模块上的富集结果，包含 AUC、NES、证据注释、模块、靶基因及权重和 `RankAtMax`。同一配对可有多行。 |
| `../rice_experimental/ctx_experimental.tsv` | 可选的独立实验来源表分析。保持两个输出目录分开，不将两张表拼接。 |

主表 9,866 个 TF–motif 配对，实验来源表 55 个配对。实验属性描述 TF 与 motif 的关系，未直接检验预测靶基因。该版兼容字段 `q=0`、`identity=1` 不能用于区分证据强度，按 `Annotation` 的 `grade` 判读。

[用正式库和第 24 步的模拟对照复现](ctx.md#主表测试) · [自备 CSV 或 TSV 输入](ctx.md#用自己的数据)。

## 本批次的行序验证

用同一份完整候选网络、Loom、排名库、主注释表和参数，分别运行原版 0.12.1 与本步入口。把 TF、motif 和模块上下文联合作为键来配对，不能按输出行号直接比较。

| 验证项 | 本次结果 |
| --- | --- |
| 两个版本的模块键、注释、AUC 和 NES | 1,341 行全部相同 |
| 原版与按库内 motif 编号独立重算的结果相比 | 1,057 行峰值或靶基因列表不同，其中 1,051 行的靶基因集合不同 |
| 修正后与独立重算结果相比 | 主表 1,341 行、实验来源表 1 行逐项一致，包含靶基因次序与权重 |
| 主表的 532 个不同配对 | 531 个来自推断或转移，1 个为其他实验来源。后者与实验来源表的命中一致 |

这里的分母是实际富集记录，同一配对可在多个模块重复出现。差异受输入与注释顺序影响，不能用本次比例估计其他项目。第 24 步的 24/32 来自模拟对照。仅看 NES 或富集行数会遗漏靶基因错位。排查时保留原始输入和软件，用独立复检确认修正结果再继续。

## 提交到 Slurm

使用 Slurm 时，以这些命令替代直接执行。按集群要求补充分区和账户，确保计算节点的 `PATH` 中有 `pixi`。资源数是本批次的申请示例。每次提交一项，查日志和作业退出状态后再提交复检。

1. 主表处理

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=24 --mem=220G --time=04:00:00 --output=04_network/32_build_%j.out --wrap='pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/run_ctx.py 04_network/grn/rice/adjacencies.tsv 03_expression/loom/rice/expression.loom main 04_network/ctx/rice --workers 16'
```

2. 主表复检

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=120G --time=04:00:00 --output=04_network/32_check_%j.out --wrap='pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/check_ctx.py 04_network/grn/rice/adjacencies.tsv 03_expression/loom/rice/expression.loom main 04_network/ctx/rice'
```

3. 实验来源表处理

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=24 --mem=220G --time=04:00:00 --output=04_network/32_buildexp_%j.out --wrap='pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/run_ctx.py 04_network/grn/rice/adjacencies.tsv 03_expression/loom/rice/expression.loom experimental 04_network/ctx/rice_experimental --workers 16'
```

4. 实验来源表复检

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=120G --time=04:00:00 --output=04_network/32_checkexp_%j.out --wrap='pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/check_ctx.py 04_network/grn/rice/adjacencies.tsv 03_expression/loom/rice/expression.loom experimental 04_network/ctx/rice_experimental'
```

5. 可选的实验来源补充复检。主表通过后提交。先检查 `32_support_作业号.out` 中的 `PASS` 和作业退出码，再读同号 TSV。

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=120G --time=01:40:00 --output=04_network/32_support_%j.tsv --error=04_network/32_support_%j.out --wrap='pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/check_experimental_support.py 04_network/grn/rice/adjacencies.tsv 03_expression/loom/rice/expression.loom 04_network/ctx/rice/ctx_main.tsv'
```
