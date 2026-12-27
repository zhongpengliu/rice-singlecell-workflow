# 34 · 整理 regulon 和成员证据

[项目首页](../../README.md) · [模块目录](../README.md) · [处理脚本](../scripts/34_export_regulons.py) · [独立复检](../scripts/check_regulons.py)

## 准备输入

使用已复检的主表 `ctx_main.tsv` 和 `auc.csv`。使用 `pyscenic` 环境。

对同一 TF 的正调控记录取并集，每个成员保留最大权重，另列所有支持这一配对的 motif 及其证据等级。按权重降序、基因号升序排列。只在写 GMT 和 TXT 时要求至少 10 个成员，包含可能出现的 TF 自身。

## 处理

进入含 `pixi.toml` 的项目目录。以下命令在计算节点直接执行。已有 `04_network/regulons/rice/` 时，请跳到复检或换新输出目录。

```bash
pixi run --locked --no-install --offline -e pyscenic python -E -s -B 04_network/scripts/34_export_regulons.py 04_network/ctx/rice/ctx_main.tsv 04_network/aucell/rice/auc.csv 04_network/regulons/rice
```

## 独立复检

复检从原始 ctx 各行重建并集、权重、证据和成员次序，对照 AUCell 列名并逐字段检查四份输出。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/check_regulons.py 04_network/ctx/rice/ctx_main.tsv 04_network/aucell/rice/auc.csv 04_network/regulons/rice
```

## 读取结果

首先在 `04_network/regulons/rice/` 下查看 `regulons.tsv`。复检成功会显示 `PASS  34`。

| 文件或图名前缀 | 内容 |
| --- | --- |
| `regulons.tsv` | 每个集合一行。`n_members` 为完整成员数，`n_nonself` 排除自身，`in_gmt` 标明是否写入基因集文件。 |
| `members.tsv` | 每个 TF–基因配对一行，列出 `weight`、`is_self` 和 `motif_grade`。同一配对的多项支持以逗号分隔。 |
| `regulons.gmt` 与 `regulons.txt` | 标签如 `TF(15g)`，第二列为集合描述。GMT 后续每列一个基因，TXT 第三列为逗号分隔的基因列表。 |

ctx 在构造模块时可以加入 TF 本身。`is_self=1` 表示成员身份，不应解释为 GRN 已检出的自调控。证据等级见[第 20 步](../../02_database/docs/20_motif_selection.md)。

## 提交到 Slurm

使用 Slurm 时，以这些命令替代直接执行。按集群要求补充分区和账户，确保计算节点的 `PATH` 中有 `pixi`。资源数是本批次的申请示例。每次提交一项，查日志和作业退出状态后再提交复检。

1. 处理

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=8G --time=00:20:00 --output=04_network/34_build_%j.out --wrap='pixi run --locked --no-install --offline -e pyscenic python -E -s -B 04_network/scripts/34_export_regulons.py 04_network/ctx/rice/ctx_main.tsv 04_network/aucell/rice/auc.csv 04_network/regulons/rice'
```

2. 复检

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=6G --time=00:20:00 --output=04_network/34_check_%j.out --wrap='pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/check_regulons.py 04_network/ctx/rice/ctx_main.tsv 04_network/aucell/rice/auc.csv 04_network/regulons/rice'
```
