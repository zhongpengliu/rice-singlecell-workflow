# 59 · 样本细胞组成与下游结果稳健性核查

[样本核查](../README.md) · [第 58 步](../step58/README.md) · [逐项运行与复检](docs/59_commands.md) · [第 60 步](../step60/README.md)

用第 33 步已有的 AUC，复核[第 35 步](../../06_downstream/docs/35_organ_activity.md)的器官平均活性和入图名单，以及[第 39 步](../../06_downstream/docs/39_rss.md)的 RSS 排名。先比较同一器官内两个样本的细胞组成，再看不同权重、样本范围和分组下的名次。

## 需要的输入

| 来源 | 必需输入 |
|---|---|
| 第 25、26 步 | `03_expression/single_cell/rice/cells.tsv` 和 `03_expression/metacells/rice/` 中的 `metacells.tsv`、`group_summary.tsv`、`cell_to_metacell.tsv` |
| 第 33 步 | `04_network/aucell/rice/auc.csv` |
| 第 35、39 步 | `06_downstream/organ_activity/rice/` 下的 `organ_mean.tsv`、`top_z.tsv`，`06_downstream/rss/rice/rss_ranks.tsv`，`06_downstream/scripts/io.R` |
| 第 57、58 步 | `08_sample_audit/` 下的 `sources/rice/samples.tsv`、`coverage/rice/flow.tsv`、`coverage/rice/replicates.tsv`、`step58/scripts/read_rice.R`、`step58/pairs/rice/pairs.tsv` 和 `paired_auc.tsv` |
| 仅 59B 补充 | 上游 `08_sample_audit/inputs/atlas/results/analysis_2026/step13_author_cells_arc_raw/` 的 `author_cell_annotations.csv` 和 `retained_cell_annotations.csv`。另需 `results/cellranger_arc/` 下 Root、Tiller_Bud、Spikelet 各两份样本的 `outs/`，含 raw 和 filtered 的 HDF5 矩阵、raw Matrix Market 文本与两套条码表 |
| 环境 | 原项目的 `pixi.toml`、`pixi.lock` 和已安装的 `r`、`base`、`pyscenic`。所有命令离线运行。`pyscenic` 在此仅提供 HDF5 和稀疏矩阵依赖 |

文库与条码的补充核查按[上游路径约定](../README.md#准备第-57-步输入)运行。处理和复检均使用同一个上游根目录。输出目录相对 `08_sample_audit/step59/`，数字仅作本批核对。

## 选择输出

| 项目 | 结果目录 | 文件和内容 |
|---|---|---|
| 59A | `composition/rice/` | `samples.tsv` 的 16 份样本总数。`composition.tsv` 的 112 个样本与原细胞类型组合，含细胞、metacell 和份额 |
| 59B | `differences/rice/` | `by_type.tsv` 的 56 对类型份额。`by_organ.tsv` 的 8 个器官总体差异及最大变化类型 |
| 59B 补充 | `origins/rice/` | `origin.tsv` 的后缀及比例舍入核查。`cross.tsv` 的 6 份 ARC 文库原配对、交换对照，共 12 行 |
| 59C | `activity/rice/` | `activity.tsv` 的 1,120 个器官与 Regulon 均值及重复差值分解，`by_organ.tsv` 的平均绝对差，`selection.tsv` 的 3 套跨器官标准差排名 |
| 59D | `rss/rice/` | `scores.tsv` 的原图谱与两份重复 RSS，共 16,380 行。`overlap.tsv` 的 117 个组间对照。`top10.tsv` 的原前 10 在每份重复中的分数、非零数量及名次 |
| 59E1 | `sensitivity/rice/` | `scenarios.tsv` 的样本范围，`scores.tsv` 的 44,940 行 RSS，`organ_mean.tsv` 的 7,280 行器官均值与变化，`selection.tsv` 的 980 行入图排名 |
| 59E2 | `review/rice/` | `summary.tsv` 的 7 项对照，`overlap.tsv` 的 290 行逐组比较，`by_group.tsv` 的 39 组保留数，`top10.tsv` 的原榜 390 个条目去向 |

### 三种保留数

1. **两份重复都有哪些共同入榜者**　看 `rss/rice/overlap.tsv` 中 `left=Rep1`、`right=Rep2` 的 `common_top5` 和 `common_top10`。这里不要求原榜也入选。
2. **原榜中哪些条目在两份重复都入选**　看 `review/rice/by_group.tsv` 的 `both5`、`both10`。细查 `rss/rice/top10.tsv` 时，前 5 还需限定原 `rank <= 5`。
3. **原榜中哪些条目在全部主对照都入选**　看 `review/rice/top10.tsv` 的 `kept5`、`kept10`。两份拆分图谱与六种主对照均有名次时，`n_available=8`。`TRUE` 表示每次都在对应名次内，`FALSE` 表示至少一次落榜。组别消失或没有可计算的名次时留 `NA`。原第 6–10 名不参与 `kept5`。分母分别看 `evaluable5` 和 `evaluable10`。

`six_organs`、`six_Rep1`、`six_Rep2` 是额外的来源敏感性分析，单列名次，不参与上述八项判定。`summary.tsv` 的 `top6`、`top30` 是第 35 步跨器官入图名单保留数。`common_top5`、`common_top10` 是第 39 步在可比分组中的原榜保留数，分母分别为 `groups × 5` 和 `groups × 10`。

## 如何复查

按[命令页](docs/59_commands.md)依次核对 59A、59B 及文库补充、59C、59D、59E1 和 59E2。单独运行 59E2 复检可以核对汇总与分表是否一致。要从输入复算各项 RSS，还要做 59D 和 59E1 复检。请保留 `python -E -s -B` 的参数，使同目录辅助模块可以导入。

[R 的 RSS 函数](scripts/rss_functions.R)沿用第 39 步的算法及排序。Python 另用[表格检查](scripts/audit_tables.py)和[独立数值公式](scripts/rss_math.py)。原榜同一个 Regulon 可出现在多个分组，统计入榜条目数时保留分组。按唯一编号计数时请看第 60 步的交叉表。
