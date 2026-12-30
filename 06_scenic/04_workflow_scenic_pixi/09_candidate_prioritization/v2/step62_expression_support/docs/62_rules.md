# 统计口径与字段

V2 中，09 目录下的 `rice` 代表所选运行名，早期模块使用已验收的 `rice` 图谱。

[返回运行说明](../README.md)

## 输入清单

路径均从含 `pixi.toml` 的项目根目录算起。脚本针对本批正式图谱固定了规模与主键检查。09 内部沿用同一运行名，前面模块仍固定读取原图谱。

| 来源 | 文件 | 用途 |
|---|---|---|
| 26 | `03_expression/metacells/rice/metacells.tsv`、同目录 `counts.rds` | 样本、原始细胞类型、细胞数、总 UMI。R 独立重建表达量 |
| 29 | `03_expression/loom/rice/expression.loom` | Python 按 `Gene`、`CellID` 对齐归一化表达 |
| 33 | `04_network/aucell/rice/auc.csv` | R 从 AUC 列复核活性恒定标志 |
| 43 | `06_downstream/correlations/rice/correlations.tsv` | Python 对齐非自身关系，核对全局检出、均值和两种相关 |
| 50 | `07_validation/integration/rice/robust_edges.tsv` | R 按 TF 与靶基因重建 187 条重点关系 |
| 57 | `08_sample_audit/coverage/rice/replicates.tsv` | R 独立获取器官、细胞类型与未知类型标志 |
| 59 | `08_sample_audit/step59/review/rice/top10.tsv` | R 重建原榜分组以及八项对照的保持情况 |
| 61 | `09_candidate_prioritization/v2/step61_ranking/ranking/rice/` 下的 `ranked_edges.tsv`、`robust.tsv`、`contexts.tsv` | 全集、重点清单与 Regulon 的 RSS 背景 |

Python 在 `pyscenic` 中用 h5py、NumPy、pandas，在 `base` 中用 NumPy、pandas。R 复检用 Matrix、matrixStats、data.table。复检脚本不调用处理脚本，也不读取处理日志判断成败。

## 62A 的统计单位

- 115,395 个细胞汇成 3,522 个 metacell。以 metacell 为单位，每个权重相等。每个器官有 Rep1 和 Rep2，8 个器官共 16 个样本。不同器官的同名 Rep1 不合并成一份样本。重复标签不提供额外的个体身份信息。
- 用第 61 步 `TF + target` 作为关系主键。`priority` 保留并列档位，`review_order` 保留原查阅顺序。按 `organ + cell_type` 分组，同名细胞类型跨器官分开。原始标签与器官均保留，例如 `Tiller_Bud` 下的 `Root_meristem`。
- 对基因 g 在 metacell m 的计数，取 `log1p(10000 × UMI[g,m] / 总UMI[m])`，分母用筛选前该列总量。表达量大于 0 计为检出。相关计算保留零值。两基因在同一个 metacell 检出，不能说明它们出现在同一个原始细胞内。

`global`、`organ`、`cell_type` 下各有 `运行名/all.tsv.gz` 和 `运行名/robust.tsv`。分组表的无前缀列为两份样本合在一起的描述，`Rep1_`、`Rep2_` 为分别计算的列。方向判断使用分别计算的结果。

| 字段 | 含义 |
|---|---|
| `n_mc`、`tf_n`、`target_n`、`joint_n` | 全部 metacell 数、TF 检出数、靶基因检出数、共同检出数。对应 `*_pct` 的分母均为本组 `n_mc`，单位为 % |
| `mean_tf`、`mean_target` | 两基因归一化后含零均值 |
| `pearson`、`spearman` | 线性相关、秩相关。并列取平均秩。少于 3 个 metacell 或有恒定表达时置为 `NA` |
| `status` | 依次检查少于 10 个 metacell（`FEW_MC`）、任一基因恒定（`CONSTANT`）、任一基因检出少于 3 个（`SPARSE`），其余为 `OK`。可计算但不满足门槛的相关值仍保留 |
| `constant_activity` | 对应 Regulon 的 AUC 是否恒定，独立于基因表达的 `status`。`model_status` 则保留第 61 步引用的模型状态 |

全局表另给出 3 个 Pearson 系数。对每个基因按器官、样本或“样本 × 原始细胞类型”分别减去所在组均值，再将全部 metacell 的残差放在一起求相关，依次为 `within_organ_r`、`within_sample_r`、`within_sample_type_r`。`r_minus_within_organ` 是原始 Pearson 减去第一项。这三项可以提示组成差异的影响，组大小和组内方差仍会影响结果。

细胞类型的背景只取**同一份样本、同一器官、该类型以外**的全部 metacell，含原有未知标签。`other_mc` 是背景 metacell 数。`delta_tf`、`delta_target` 是本类型均值减去背景均值。`delta_joint_pp` 是共同检出率减去背景共同检出率，单位为百分点。`equal_joint_pp` 先分别计算每个其他类型的共同检出率，再以类型等权平均作为背景。它只改变共同检出率对照的权重。无背景时各差值留空，写为 `NA`。

## 62B 的判断规则

两份样本都为 `OK` 时才判方向。检查每份样本的 Pearson 和 Spearman，绝对值不超过 `1e-10` 的数按零处理。差值的“较高”也要求大于 `1e-10`。`min_corr` 是四个相关系数的最小值，带正负号。`min_joint` 是两份样本共同检出数中的较小值。

| `paired` | 判定 |
|---|---|
| `BOTH_POS` | 两份样本各自的两个系数都为正 |
| `BOTH_NEG` | 两份样本各自的两个系数都为负 |
| `OPPOSITE` | 一份样本两个系数均为正，另一份两个系数均为负 |
| `MIXED` | 其余可评估情况，如两种系数方向不一或出现零 |
| `UNAVAILABLE` | 一份或两份样本未达到 `OK` |

**分组标签。** `1` 表示达到本条判据，`0` 表示可评估但未达到，`NA` 表示无法评估或不适用。这里采用的是本步的探索性门槛，没有通过外部数据校准。

1. `co_positive` 要求 `BOTH_POS` 且两份样本中各至少 3 个 metacell 共同检出。器官和细胞类型均计算。
2. 只有具体细胞类型才做相对比较。两份样本都要为 `OK`，各自至少有 10 个背景 metacell。`SP-unknown`、`Seed-unknown` 仍报告表达及方向，但不对它们下特异性结论。满足这些前提称为可比。
3. `higher` 要求两份样本的 `delta_tf`、`delta_target`、`delta_joint_pp` 都为正。它可单独成立，尚未要求正相关。
4. `localized` 要求同时满足 `co_positive` 和 `higher`，并且两份样本的 `equal_joint_pp` 也都为正。`min_delta_pp` 和 `min_equal_pp` 分别取两份样本在两种比较下的较小差值。
5. `sensitivity` 为加严复查。仅在 `localized=1` 的行中，四个系数都至少为 0.30，且两种共同检出率差在两份样本中均至少为 10 个百分点，才记为 1。加严结果是基础结果的子集。

**RSS 背景。** `rss_organ` 对应原器官榜，`rss_type` 对应跨器官汇总的同名类型榜，后者将两种未知标签映射到 `Unknown`。`KEPT` 为八项对照均保留前 10，`DROPPED` 为在可比情况下曾跌出，`UNAVAILABLE` 为无法完成八项比较，`NOT_LISTED` 为未在原榜前 10。器官行的 `rss_type` 写为 `NA`。RSS 反映整个 Regulon 的活性分布，不参与单条关系的判定。

## 怎么数关系

在 `review/运行名/` 下按以下粒度查找。`robust` 是 `all` 的子集。`robust` 与 `remaining` 互斥。`01A`、`01B` 合起来才是 `robust`。TF 与靶基因可能跨队列重复。

| 表 | 统计单位 |
|---|---|
| `contexts.tsv.gz`、`robust_contexts.tsv` | 关系 × 分组，先 8 个器官再 56 个器官内细胞类型，每组按 `review_order` 排序 |
| `all_edges.tsv`、`robust_edges.tsv` | 每个 TF 与靶基因组合一行。`organ_*`、`cell_type_*` 统计不同分组数。`evaluable` 是可判方向的组数，`comparable` 是能作类型比较的组数 |
| `by_group.tsv` | 同一分组分别统计 `robust` 和 `remaining`，每行按关系计。算比例时用本组可评估或可比较的关系数 |
| `summary.tsv`、`by_tf.tsv` | 各队列、各 TF 内按关系去重。任意一组符合即可计入相应列，同一关系可在不同组出现不同方向 |

逐关系表的 `localized_types` 用 `器官=类型` 列出满足基础条件的组合，多个组合用竖线分隔。`NONE` 表示有可比组但没有命中，`NA` 表示无可比组。**读任何计数 0 都要同时看分母。** 逐关系统计中，`positive + negative + opposite + mixed = evaluable`。`co_positive` 是 `positive` 的子集。汇总表中的 `overall_positive` 要求全局 `OK` 且两个系数均为正。`within_organ_negative` 和 `within_stratum_negative` 统计全局 Pearson 为正，在去除器官或样本内细胞类型均值后变为负的关系数。

## 复检和解读范围

62A 复检按基因与 metacell 编号从第 26 步重建表达，显式取同样本的其他类型为背景，逐组比较每一列、缺失值、顺序及重点子集。62B 复检从已经复核的 62A 全量表重新判定方向和背景条件，另查第 57、59 步，核对 7 张表。数值比较的绝对误差须小于 `2e-9`。如输出中断或检查报错，保留当前目录，修正原因后用新运行名从第 61 步重新建立同名输入。

这里的细胞类型特异性指**相对本样本其余类型的表达偏高和方向一致**。它不要求高于每一种其他类型，也不表示只在这一类细胞中表达。可比组越多，至少命中一次的机会越多。低表达、组内变化小、测序深度和细胞组成均可能影响相关。每个器官仅有两份样本，metacell 数不能用作独立生物学重复数。本步不报告显著性，不推断激活、抑制或直接因果作用。
