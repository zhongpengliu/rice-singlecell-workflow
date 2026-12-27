# 37 · 调控子活性的 UMAP 和 PCA

[项目首页](../../README.md) · [模块目录](../README.md) · [处理脚本](../scripts/37_embedding.R) · [独立复检](../scripts/check_embedding.R)

## 准备输入

使用第 33 步 `auc.csv` 和第 26 步 `metacells.tsv`。至少需要 31 个 metacell 和 3 个非恒定 regulon。

UMAP 直接使用所有 AUC 列，距离用 `correlation`，邻居数 30，`min_dist=0.3`、`spread=1`、种子 42，计算及优化均用单线程。PCA 排除恒定列，按列中心化并除以标准差，将标准化数值截在 ±10。计算前 `min(50, metacell 数 − 1, 非恒定列数 − 1)` 个主成分。

按器官及细胞类型分别着色。由 `is_unknown_cell_type` 标出的记录在细胞类型图中归入 `Unknown`，原始注释表不变。

## 处理

进入含 `pixi.toml` 的项目目录。以下命令在计算节点直接执行。已有 `06_downstream/embedding/rice/` 时，请跳到复检或换新输出目录。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/37_embedding.R 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/embedding/rice
```

## 独立复检

独立计算标准化矩阵、特征值和载荷投影，核对坐标、载荷正交性及方差比例。在同一环境和线程设置下重跑 UMAP，最大绝对坐标差须在 1e−5 以内。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/check_embedding.R 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/embedding/rice
```

## 读取结果

首先在 `06_downstream/embedding/rice/` 下查看 `umap.tsv`。复检成功会显示 `PASS  37`。

| 文件或图名前缀 | 内容 |
| --- | --- |
| `umap.tsv`、`pca.tsv` | 每个 metacell 一行，第一列 `id` 关联第 26 步元数据。 |
| `loadings.tsv`、`variance.tsv` | 每个 regulon 的主成分载荷，以及各主成分的标准差、解释比例和累计比例。恒定列的载荷记 `NA`。 |
| `umap_organ`、`umap_cell_type`、`pca_organ`、`pca_cell_type` | 相同坐标按两种标签展示。 |
| `elbow`、`loadings` | 解释比例柱状图和 PC1、PC2 载荷图。载荷图最多标注距原点最远的 10 个集合。 |

这里使用调控子活性，不沿用第 26 步计算距离时按器官建立的表达 PCA。降维仅用于探索相似性。不同平台若出现坐标差异，先复查锁文件、线程与数值库。

## 提交到 Slurm

使用 Slurm 时，以这些命令替代直接执行。按集群要求补充分区和账户，确保计算节点的 `PATH` 中有 `pixi`。资源数是本批次的申请示例。每次提交一项，查日志和作业退出状态后再提交复检。

1. 处理

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=16G --time=00:40:00 --output=06_downstream/37_build_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/37_embedding.R 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/embedding/rice'
```

2. 复检

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=14G --time=00:40:00 --output=06_downstream/37_check_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/check_embedding.R 04_network/aucell/rice/auc.csv 03_expression/metacells/rice/metacells.tsv 06_downstream/embedding/rice'
```
