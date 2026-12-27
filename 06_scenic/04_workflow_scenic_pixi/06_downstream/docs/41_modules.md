# 41 · 划分 CSI 模块并汇总活性

[项目首页](../../README.md) · [模块目录](../README.md) · [处理脚本](../scripts/41_modules.R) · [独立复检](../scripts/check_modules.R)

## 准备输入

输入第 33 步 `auc.csv`、第 26 步 `metacells.tsv`、第 40 步目录、一个新输出目录、模块数和第 37 步 `umap.tsv`。请先复检这几项输入。

用 `cutree(tree, k = 4)` 作为本次探索性分组，同时单列旧版高度 `h = 6` 的分配用于比较。两种规则可能得到不同的组数。`4` 是示例参数，不是从本批次自动估计的最优值。可在新的输出目录比较其他 k，范围为 2 到非恒定集合数。处理与复检要用相同的 k。

先对每个 metacell 的模块内 regulon 求等权均值，再对组内 metacell 求均值。绘图复用第 37 步坐标，不再做降维。

## 处理

进入含 `pixi.toml` 的项目目录。以下命令在计算节点直接执行。已有 `06_downstream/modules/rice/` 时，请跳到复检或换新输出目录。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/41_modules.R 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/csi/rice 06_downstream/modules/rice 4 06_downstream/embedding/rice/umap.tsv
```

## 独立复检

直接扫描树的合并表还原两种划分，用成员权重矩阵重算模块均值和组均值，核对 UMAP 坐标。`same_as_h6 FALSE` 表示两种划分不同，复检会如实报告。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/check_modules.R 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/csi/rice 06_downstream/modules/rice 4 06_downstream/embedding/rice/umap.tsv
```

## 读取结果

首先在 `06_downstream/modules/rice/` 下查看 `modules.tsv`。复检成功会显示 `PASS  41`。

| 文件或图名前缀 | 内容 |
| --- | --- |
| `modules.tsv` | 按 regulon 列出指定 k 的 `module` 和旧高度的 `at_h6`。未参与建树的恒定集合记 `NA`。 |
| `activity.tsv`、`organ.tsv`、`cell_type.tsv` | 每个 metacell 及不同组别的模块平均 AUC。 |
| `tree_cut`、`cuts`、`module_csi` | 切树框、合并高度和带模块标记的 CSI 热图。 |
| `organ`、`cell_type`、`umap.tsv`、`umap_M*` | 组均值热图、复用坐标和按模块着色的 UMAP。每个模块单独显示本模块的色阶。 |

`M1` 等编号按本次树的标签顺序分配。跨批次或跨 k 比较要按成员重叠核实，不能仅匹配编号。

## 提交到 Slurm

使用 Slurm 时，以这些命令替代直接执行。按集群要求补充分区和账户，确保计算节点的 `PATH` 中有 `pixi`。资源数是本批次的申请示例。每次提交一项，查日志和作业退出状态后再提交复检。

1. 处理

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=8G --time=00:25:00 --output=06_downstream/41_build_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/41_modules.R 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/csi/rice 06_downstream/modules/rice 4 06_downstream/embedding/rice/umap.tsv'
```

2. 复检

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=6G --time=00:15:00 --output=06_downstream/41_check_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/check_modules.R 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/csi/rice 06_downstream/modules/rice 4 06_downstream/embedding/rice/umap.tsv'
```
