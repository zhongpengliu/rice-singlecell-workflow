# 40 · 计算 CSI 并构建聚类树

[项目首页](../../README.md) · [模块目录](../README.md) · [处理脚本](../scripts/40_csi.R) · [独立复检](../scripts/check_csi.R)

## 准备输入

输入第 33 步 `auc.csv` 和第 26 步 `metacells.tsv`。至少有三个活性非恒定的 regulon。

先取非恒定列计算活性之间的 Pearson 相关。对每一对 i、j，排除 i 和 j 后，在第 i 行和第 j 行分别数出严格小于两者相关系数的元素。两行计数之和除以两行比较总数即 CSI。对角线只排除自身。保留严格小于的并列规则。

用 `hclust(dist(1 - csi), method = "complete")` 建树。距离取 `1 − CSI` 各行向量之间的欧氏距离。此处只建树，不切模块。

## 处理

进入含 `pixi.toml` 的项目目录。以下命令在计算节点直接执行。已有 `06_downstream/csi/rice/` 时，请跳到复检或换新输出目录。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/40_csi.R 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/csi/rice
```

## 独立复检

用标准化矩阵乘积核对 Pearson，用最小秩减一重算严格小于的个数，核对 CSI 及树的合并关系、高度与叶序。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/check_csi.R 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/csi/rice
```

## 读取结果

首先在 `06_downstream/csi/rice/` 下查看 `csi.tsv`。复检成功会显示 `PASS  40`。

| 文件或图名前缀 | 内容 |
| --- | --- |
| `pearson.tsv`、`csi.tsv` | 保留所有集合的行与列，零方差集合对应位置为 `NA`。 |
| `tree.rds`、`heights.tsv`、`leaf_order.txt` | 无缺失子矩阵的层次聚类树、每一步合并高度和叶序。第 41 步读取未舍入的原树。 |
| `csi.pdf`、`csi.png` | 按同一棵树排列的 CSI 热图。集合数超过 40 时请按叶序文件查名称。 |

CSI 表示两个调控子的相对共活性，数值会随参与比较的调控子集合改变。高分不说明两个 TF 直接互相结合或调控。

## 提交到 Slurm

使用 Slurm 时，以这些命令替代直接执行。按集群要求补充分区和账户，确保计算节点的 `PATH` 中有 `pixi`。资源数是本批次的申请示例。每次提交一项，查日志和作业退出状态后再提交复检。

1. 处理

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=12G --time=00:40:00 --output=06_downstream/40_build_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/40_csi.R 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/csi/rice'
```

2. 复检

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=6G --time=00:20:00 --output=06_downstream/40_check_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/check_csi.R 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/csi/rice'
```
