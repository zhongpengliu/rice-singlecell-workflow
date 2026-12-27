# 42 · 核对 TF–靶基因边权

[项目首页](../../README.md) · [模块目录](../README.md) · [处理脚本](../scripts/42_importance.py) · [独立复检](../scripts/check_importance.R)

## 准备输入

输入第 34 步完整成员目录和第 31 步 `adjacencies.tsv`。用 `pyscenic` 环境处理，`r` 环境独立复检。

以 `TF` 和 `target` 两列组成的键精确连接。处理时逐行扫描完整 GRN，只保存第 34 步需要的配对。所有非自身成员必须找到对应边，权重应与 ctx 一致。自身项缺少 GRN 边时保留 `NA`，不补成零。

## 处理

进入含 `pixi.toml` 的项目目录。以下命令在计算节点直接执行。已有 `06_downstream/importance/rice/` 时，请跳到复检或换新输出目录。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 06_downstream/scripts/42_importance.py 04_network/regulons/rice 04_network/grn/rice/adjacencies.tsv 06_downstream/importance/rice
```

## 独立复检

R 用 `data.table` 读回整张 GRN，以两列连接重新查找所有边，再从 GMT 本身核对集合是否入选。复检内存需求可能高于流式处理。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/check_importance.R 04_network/regulons/rice 04_network/grn/rice/adjacencies.tsv 06_downstream/importance/rice
```

## 读取结果

首先在 `06_downstream/importance/rice/` 下查看 `tf_target.tsv`。复检成功会显示 `PASS  42`。

| 文件或图名前缀 | 内容 |
| --- | --- |
| `tf_target.tsv` | 保留调控子、TF、成员、ctx 权重、自身标记和证据等级，追加 `importance` 与 `in_gmt`。 |
| `by_tf.tsv` | 按 TF 给出成员数、非自身边数、重要性最小值、中位数、最大值及是否纳入 GMT。 |

自变量、训练数据、随机种子不同，重要性会变化。缺失边、重复边或权重不一致时，先排查是否混入了其他批次、截断表或旧版连字符编号。

## 提交到 Slurm

使用 Slurm 时，以这些命令替代直接执行。按集群要求补充分区和账户，确保计算节点的 `PATH` 中有 `pixi`。资源数是本批次的申请示例。每次提交一项，查日志和作业退出状态后再提交复检。

1. 处理

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=8G --time=00:35:00 --output=06_downstream/42_build_%j.out --wrap='pixi run --locked --no-install --offline -e pyscenic python -I -B 06_downstream/scripts/42_importance.py 04_network/regulons/rice 04_network/grn/rice/adjacencies.tsv 06_downstream/importance/rice'
```

2. 复检

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=20G --time=00:40:00 --output=06_downstream/42_check_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/check_importance.R 04_network/regulons/rice 04_network/grn/rice/adjacencies.tsv 06_downstream/importance/rice'
```
