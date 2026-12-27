# 36 · 绘制一个 TF 的候选靶基因网络

[项目首页](../../README.md) · [模块目录](../README.md) · [处理脚本](../scripts/36_network.R) · [独立复检](../scripts/check_network.R)

## 准备输入

输入第 34 步完整输出目录。可在输出路径之后给出一个确切的 TF 编号，例如 `LOC_Os03g60080`，需要先确认它在 `regulons.tsv` 中。处理和复检的可选参数要相同。

未指定 TF 时选择成员数最多的集合，并列时取编号升序的第一个。先保存完整成员表，再排除自身项绘制有向网络。超过 50 个非自身成员时，完整图隐藏外围文字，另绘一张带基因编号和权重的局部图。

## 处理

进入含 `pixi.toml` 的项目目录。以下命令在计算节点直接执行。已有 `06_downstream/network/rice/` 时，请跳到复检或换新输出目录。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/36_network.R 04_network/regulons/rice 06_downstream/network/rice
```

## 独立复检

从全表重新选取 TF，读回 GraphML，核对节点数、方向、边集合、无自环及 TSV 内容。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/check_network.R 04_network/regulons/rice 06_downstream/network/rice
```

## 读取结果

首先在 `06_downstream/network/rice/` 下查看 `network.graphml`。复检成功会显示 `PASS  36`。

| 文件或图名前缀 | 内容 |
| --- | --- |
| `selected_members.tsv` | 所选集合的所有成员及证据，包括可能的自身项。 |
| `edges.tsv`、`network.graphml` | 指向非自身候选靶基因的有向边，可在 Cytoscape 中打开 GraphML。 |
| `network.pdf`、`network.png` | 等宽连线表示成员关系。环形位置不表示表达距离或证据等级。 |
| `network_top.pdf`、`network_top.png` | 仅在非自身成员超过 50 个时生成。标出第 34 步成员权重最高的 20 条非自身边，权重相同按编号升序。条长相对本图最大值，数字为原始权重。 |

这是绘图选择，完整网络和后续计算保留其余边。要比较权重，参见[第 42 步](42_importance.md)。集合大并不等于调控作用更强。

## 提交到 Slurm

使用 Slurm 时，以这些命令替代直接执行。按集群要求补充分区和账户，确保计算节点的 `PATH` 中有 `pixi`。资源数是本批次的申请示例。每次提交一项，查日志和作业退出状态后再提交复检。

1. 处理

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=8G --time=00:20:00 --output=06_downstream/36_build_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/36_network.R 04_network/regulons/rice 06_downstream/network/rice'
```

2. 复检

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=6G --time=00:15:00 --output=06_downstream/36_check_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 06_downstream/scripts/check_network.R 04_network/regulons/rice 06_downstream/network/rice'
```
