# 第 61 步 · 排序规则与证据边界

V2 中，09 目录下的 `rice` 代表所选运行名，早期模块使用已验收的 `rice` 图谱。

[返回使用说明](../README.md) · [处理](../scripts/61_prioritize.py) · [独立复检](../scripts/check_prioritization.R)

**用途是为候选关系安排查阅顺序。** 数字档按单条关系的结合证据确定，字母档描述对应 Regulon 的 RSS 稳健性。这个顺序是本步采用的筛选规则，尚未用独立真实标签校准。每个 TF 的全体候选共享同一份 Regulon 结果。切勿将这种共享信息当成多次独立的靶基因验证。

## 先看数字档

仅给同一条 `TF + target` 关系分配一个档位。按下表从上到下取第一项符合的条件。数字档和第 46 步的 `grade` 分列保存。

| 数字 | `binding` 和入档条件 | 本批关系数 |
|---|---|---:|
| 01 | `P1_ALL_96`。P1 近峰顶，纳入、可评估、命中均为 96 | 187 |
| 02 | `P1_LIMITED_64`。纳入 96，只有 64 种可评估且均命中。其余近峰顶的 P1 记 `P1_NEAR50`，同档分列 | 4 + 142 |
| 03 | `P1_OTHER`。未满足近峰顶条件的 P1 | 31 |
| 04 | `P2_NEAR50`。P2 近峰顶 | 126 |
| 05 | `P2_OTHER`。其余 P2 | 31 |
| 06 | `P3`。跨板峰重叠，未同时满足峰顶互相支持和唯一归属 | 101 |
| 07 | `P4`。有多样本信号支持，缺少合格的跨板重叠峰对 | 6 |
| 08 | `SUMMIT_MULTI`。有多个样本峰顶，但未进入第 46 步分级 | 112 |
| 09 | `SUMMIT_ONE`。只有一个样本峰顶 | 282 |
| 10 | `INTERVAL_ONLY` 和 `COLD_OVERLAP`。分别是仅有区间相交、冷响应合并表相交 | 33 + 95 |
| 11 | `NO_OVERLAP` 实测未见相交，`NO_ASSAY` 缺匹配实验，`OUT_OF_SCOPE` 在可比范围外 | 849 + 17,425 + 0 |

- P1 和 P2 的合格峰对均跨板，两个峰顶均位于两峰交集中，且各自只归属该启动子。P1 的两个信号均严格高于各自的同板最大对照。P2 达到中位数门槛。这里把严格信号门槛放在位置条件之前，因此 03 先于 04。
- `near50=1` 采用第 48 步判据，同一完整 motif 位点到两个峰顶的距离均不超过 50 bp。`max_bp` 是两侧距离中较大的值。`fixed_near50` 记录先定峰对后检查位置的结果。`motif_id`、`site_start0`、`site_end0`、`site_strand` 和 `supporting_gsms` 用于追溯。区间左闭右开、从 0 开始。
- `included`、`evaluable`、`hits` 依次是纳入、可评估和命中的设置数。改变信号门槛、选峰方式、染色体范围、位点门槛和距离时复用同一批数据。96 个设置不是 96 个实验重复。P2 没有最严信号条件，ChrSy、ChrUn 不参加常规染色体子集，`review_sequence=1` 提醒回查。不同分母不按百分比直接比较。
- 10、11 档是查阅队列，务必一起看 `source` 和 `dap_status`。合并表不等于单样本峰顶支持。实验覆盖空缺、在当前条件下未见相交、超出可比范围含义不同，均不能据此排除调控。下游如只分析有实验的关系，应先排除 `NO_ASSAY` 和 `OUT_OF_SCOPE`。

## 再看字母档

按完整 `regulon` 对齐。原榜是第 39 步每个器官和每个合并细胞类型的前 10。第 59 步的八项主对照包括 Rep1、Rep2、样本等权、类型等权、去旗叶、去未知类型、成对排除任一重复少于 3 个 metacell 的组合及联合条件。可比较要求 **八项均有名次**。另三项六器官结果仅供回查。

| 字母 | `pattern` | 如何理解 |
|---|---|---|
| A | `all_comparable` | 至少一组可比，且每一可比组在八项主对照中均保留前 10 |
| B | `mixed` | 至少一组始终保留，另有可比组曾跌出 |
| C | `none_retained` | 有可比分组，所有可比组均至少跌出一次 |
| C | `unavailable` | 原榜入选过，但没有组能完成八项比较 |
| C | `not_listed` | 从未进入原榜前 10，包含活性恒定的情况 |

**C 中最后两种不作失败计数。** `n_top10 = n_evaluable + n_unavailable`。有可比组时，`n_retained + n_dropped = n_evaluable`。没有可比组时保留和跌出两列均为 `NA`。A 可能只有 1/1，也可能有多组。A 优先于 B 是为了先查跨条件一致的可比分组，不能据此断定 1/1 比 5/6 更可靠。研究指定器官时请直接核对该组的 `kept10`。

`contexts.tsv` 的 `organ` 和 `cell_type` 是两套分组。原本分开的未知类型按第 39 步归入 `Unknown`。`organs`、`samples`、`cells`、`metacells` 由第 57 步覆盖表还原。`includes_flag_leaf` 表示本组包含旗叶来源，不表示本组存在 1,169 个缺失细胞。相同细胞会分别进入器官与细胞类型的统计，同一组的规模又会随原榜条目重复。不可直接跨行相加。

## 同档如何展示

1. 同一 TF、同一档按 `max_bp` 从小到大排列，缺失排最后。距离并列时按第 42 步 `importance` 从高到低，再按靶基因编号排序。`weight` 与 `importance` 来自同一网络，不重复加权。
2. 在同档内先列各 TF 的第一条，再按同样方式列第二条，依此类推。`turn` 是本档本 TF 的轮次，同轮只按 TF 编号排列。不同 TF 的网络权重没有直接比较。不同档位之间不交错。
3. `priority` 是共同优先级。`review_order` 是全表的唯一行序。`tf_rank` 是同一 TF 跨所有档位的查阅名次。`by_tf.tsv` 的 `first_target` 就是本 TF 的 `tf_rank=1`，所有 TF 都有一行。`assayed=0` 的首选仅靠网络排序。
4. `by_tf.tsv` 的 `retained_groups`、`dropped_groups`、`unavailable_groups` 用竖线分开，条目保留 `organ=` 或 `cell_type=` 前缀。列表空缺时用相应数量和 `pattern` 区分无条目与无法比较。按 `regulon` 查 `contexts.tsv` 可读到原名次、全部对照名次及 `kept5`、`kept10`。请勿把分组长表直接并入关系表后重新统计边数。

## 只作标记的证据

- `tf_bg_p1_pass` 按第 47 步 P1 的背景检验判定，BH 校正 q < 0.05 且观察数高于背景期望。期望为零时不依赖倍数。`tf_pos_p1_pass` 按第 48 步固定峰对 P1 位置检验 q ≤ 0.05 判定。两项均属于 TF。`1` 为通过，`0` 为未通过，`NA` 为不可用。单条边还须单看 `match_status`。TF 整体检验不提供单条边的 q 值。
- `status`、`boundary` 和 `sample` 取第 58 步使用 16 个样本 ID 的主模型。`REGULAR`、`BOUNDARY`、`CONSTANT` 分别表示常规、边界和恒定。`sample` 是样本项方差比例。`positive_mc`、`positive_pairs` 和三种相关系数可帮助识别稀疏信号。边界拟合不自动降档，恒定活性不提供可解释的特异性排名。
- `in_gmt` 与 `motif_grade` 沿用原网络和注释。DAP-seq 支持体外结合，RSS 描述整个 Regulon 的相对特异性。二者不能确认体内直接调控、方向、特定细胞中该靶基因的响应或因果关系。`(+)` 是原网络命名。

## 输入清单

所有路径相对于项目根目录。此版面向已核查的日本晴 `rice` 图谱。脚本检查本批次规模、样本命名和基准集合。换数据集时应先重新设计分组和验收基线。

**处理读取 7 张表。**

| 来源 | 位置 |
|---|---|
| 47 | `07_validation/enrichment/rice/permute/by_tf.tsv` |
| 50 | `07_validation/integration/rice/all_edges.tsv` |
| 57 | `08_sample_audit/coverage/rice/flow.tsv`、`replicates.tsv` |
| 58 | `08_sample_audit/step58/review/rice/variance.tsv` |
| 59 | `08_sample_audit/step59/review/rice/top10.tsv` |
| 60 | `08_sample_audit/step60/cross/rice/regulons.tsv` |

**只读复检另从分表重建预期结果。** 除第 47 步检验原表外，还需要以下输入。

| 来源 | 位置 |
|---|---|
| 39、42 | `06_downstream/rss/rice/rss_ranks.tsv`、`06_downstream/importance/rice/tf_target.tsv` |
| 45、46 | `07_validation/dap/rice/edges.tsv`、`07_validation/evidence/rice/graded_edges.tsv` |
| 47 | `07_validation/enrichment/rice/match/matches.tsv` |
| 48 | `07_validation/motif_position/rice/position/by_edge.tsv`、`07_validation/motif_position/rice/centrality/by_tf.tsv` |
| 49 | `07_validation/robustness/rice/grid/by_edge.tsv` |
| 58 | `08_sample_audit/step58/fits/samples/rice/fits.tsv`、`08_sample_audit/step58/pairs/rice/regulons.tsv` |
| 59 | `08_sample_audit/step59/composition/rice/composition.tsv`、`08_sample_audit/step59/rss/rice/scores.tsv`、`08_sample_audit/step59/sensitivity/rice/scores.tsv` |

复检重新计数参数命中、计算两套 BH 校正、核对名次与样本覆盖，独立重建排序、TF 首选和汇总。只比对本步结果。没有重新调用峰、拟合方差模型、推断网络、计算 AUC 或从表达矩阵重算 RSS。
