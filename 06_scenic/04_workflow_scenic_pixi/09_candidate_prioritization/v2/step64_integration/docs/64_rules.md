# 第 64 步 · 分级规则与证据边界

V2 中，09 目录下的 `rice` 代表所选运行名，早期模块使用已验收的 `rice` 图谱。

[返回运行和查表说明](../README.md)

本步回答三个问题。一条候选有哪些结合和表达依据？哪些依据只属于 TF、Regulon 或整个队列？如果先查少量关系，哪些组别值得回看，哪些地方仍有缺口？

## 输入清单

所有路径从含 `pixi.toml` 的项目根目录算起。适用于已完成第 63 步的这批日本晴图谱。脚本包含固定的规模、主键和档位检查。只换运行名不会切换上游数据集。

| 来源 | 目录与文件 | 作用 |
|---|---|---|
| 20 | `02_database/motif_selection/selected_pairs.tsv` | 用 TF 与代表 motif 编号查对应注释等级和来源 |
| 47、50 | `07_validation/enrichment/rice/permute/by_tf.tsv`、`07_validation/integration/rice/` 下的 `all_edges.tsv`、`robust_edges.tsv` | 复检时独立恢复结合类别、TF 背景检验和 187 条重点主键 |
| 57–59 | `08_sample_audit/coverage/rice/replicates.tsv`、`08_sample_audit/step58/review/rice/variance.tsv`、`08_sample_audit/step59/review/rice/top10.tsv` | 复检原始细胞类型、样本模型和分组排名的保持情况 |
| 61 | `09_candidate_prioritization/v2/step61_ranking/ranking/rice/` 下的 `ranked_edges.tsv`、`robust.tsv` | 19,424 条完整候选与第 61 步排序，187 条重点清单 |
| 62 | `09_candidate_prioritization/v2/step62_expression_support/` 下的 `cell_type/rice/robust.tsv`、`review/rice/all_edges.tsv` 和 `review/rice/robust_contexts.tsv` | 全局相关、两份样本和类型内表达支持、RSS 背景 |
| 63A | `09_candidate_prioritization/v2/step63_robustness/sensitivity/rice/` 下的 `all_edges.tsv`、`robust_contexts.tsv`、`support.tsv.gz` | 组别、每个设置的分母和命中、方向冲突 |
| 63B–D | 同一 `step63_robustness/` 下的 `matching/rice/matches.tsv.gz`、`comparison/rice/robust.tsv`、`comparison/rice/contrasts.tsv`、`permutation/rice/tests.tsv` | MAIN10 匹配覆盖、核查重点分组、总体效应和置换检验 |

## 64A　按证据的统计单位整合

1. **关系表** `evidence/运行名/all_edges.tsv`。联合主键为 `TF + target`。`review_order` 是第 61 步的展示顺序，`priority` 和 `tf_rank` 是原档位和 TF 内名次。同一靶基因可以属于不同 TF。处理端先检查重复、缺失和公共字段，再按键对齐。没有因缺实验或缺匹配而删除记录。
2. **组别表** `robust_contexts.tsv`。在关系主键上加 `organ + cell_type`。187 条关系各保留 56 个组合。第 62 步 `cell_type=ALL` 的整器官行不参与类型判断。保留两份样本各自的 metacell 数、共同检出数、Pearson、Spearman、样本方向和 RSS 状态。
3. **队列检验表** `cohort_tests.tsv`。按 `design + setting + weighting` 对齐第 63C、63D 步。`diff_pp` 是重点率减分层加权参考率，单位为百分点。`p_two_sided` 和 `p_holm` 是整体的置换 P 值和 16 项 Holm 校正值，不参与逐关系分档。

### 三项容易混淆的证据

| 字段 | 用法和限制 |
|---|---|
| `dap_match_status` 与 `expr_match_status` | 前者对应第 47 步基因背景匹配，后者对应第 63 步同 TF 表达背景。`expr_block` 给出主匹配层，`expr_n_focus`、`expr_n_reference` 是层内双方的关系数。`MATCHED` 只说明可以比较 |
| `dap_grade` 与 `motif_link_grade` | 前者为第 46 步结合峰与信号分级。后者是第 48 步代表位点对应的 TF–motif 配对在第 20 步的来源等级。只在有代表位点时报告。`C` 表示推断、转移或二者兼有，详见 `motif_basis`。没有位点时该列为 `NA`，不表示整个网络没有 motif 注释 |
| `tf_bg_p1_pass`、`tf_pos_p1_pass` 与 `model_status` | 前两列是 TF 层面的 P1 背景和位置检验。模型状态及 `boundary` 来自第 58 步按 16 个样本 ID 的 Regulon 模型。`REGULAR`、`BOUNDARY` 和 `CONSTANT` 分别为常规、边界和恒定。它们作为回查标记，不分摊给单条关系计分 |

位点 `site_start0`、`site_end0` 采用 MSU7 坐标，起点从 0 开始、终点不含。`max_bp` 是代表位点中心到两个峰顶距离中较大的一个。`supporting_gsms` 记录支持样本。`review_sequence=1` 提醒回查 ChrSy 或 ChrUn。`within_organ_r`、`within_sample_r` 和 `within_sample_type_r` 为按相应分组去均值后计算的 Pearson，仅作组成影响提示。

## 64B　先确定证据档位

这里的分级是本步采用的查阅规则，没有用独立真实标签校准过概率。先固定第 50、61 步的 `P1_ALL_96` 重点集合，再按表达支持分档。该集合在 P1 严格信号条件下有近峰顶位点，96 种结合参数均可评估且命中。沿用第 62、63 步的表达条件，没有新增数值阈值。

- **基础表达支持**要求同一器官内同一原始类型的两份样本均可评估，样本内 TF 与靶基因的 Pearson、Spearman 均为正，各至少 3 个 metacell 共同检出，两基因的表达均值和两种背景权重下的共同检出率差均为正。每份样本的当前类型和其余类型合计各至少 10 个 metacell。
- **加严表达支持**在此基础上要求四个相关系数均 ≥ 0.30，两份样本在两种背景下的共同检出率差均 ≥ 10 个百分点，对应 `M10_R30_D10`。
- **完整 27 项**为最低 metacell 数 10、15、20，最低相关 0.20、0.30、0.40，最低共同检出率差 5、10、15 个百分点的交叉。`settings_tested` 是可评估的设置数，`settings_hit` 是至少一个组满足的设置数。要求 27/27 才算全满足。由于最严的组合也包含在内，至少有一个组满足 `M20_R40_D15`。9/9 和 18/18 不能算入。

重点档位按下表从上到下取第一项满足者，每条关系只出现一次。`expression_level` 对全量关系使用同一套判断。

| `final_grade` | `expression_level` | 187 条中的判据 |
|---|---|---|
| G1 | ALL_27 | 全部 27 项满足 |
| G2 | STRICT | 至少一个组合满足原加严条件，未达到 G1 |
| G3 | BASE_ONLY | 至少一个组合满足基础条件，无加严命中 |
| G4 | NO_HIT | 有可比组，未见基础命中。仍有原结合证据 |
| GU | UNAVAILABLE | 没有可比组。无法给出表达判断，不能按失败处理 |

其余候选按下表保留结合证据类别，同时保留原 `binding` 和表达层。参考类不参加本轮优先查阅。同一表达层可以出现在不同结合类别里。

| 参考类 | 原结合状态 |
|---|---|
| `REF_P1` | 其余 P1，含部分可评估的 `P1_LIMITED_64`、`P1_NEAR50`、`P1_OTHER` |
| `REF_P2` | P2 近峰顶和其余 P2 |
| `REF_P34` | P3 或 P4 |
| `REF_PEAK` | 多样本峰顶、单样本峰顶、区间重叠或冷响应合并表重叠。保留 `source` 和 `dap_status` 供区分 |
| `REF_NO_OVERLAP` | 有对应实验，当前条件下未见峰相交 |
| `REF_NO_ASSAY` | 没有匹配实验，不能当作已知阴性 |
| `REF_OUT_OF_SCOPE` | 超出可比范围，本批无记录 |

## 再看匹配、方向和查阅路径

**匹配覆盖。** MAIN10 只在相同 TF 内匹配靶基因全局表达、检出率和可比组数。`NO_REFERENCE` 为层内没有适合的参考，`UNAVAILABLE` 为无可比组。背景缺口只影响查阅标记，不单独改变 G1–G4。

**方向。** 在可比组内，两份样本各自两种相关系数同号且样本间方向相反，计入 `opposite_groups`。四个系数绝对值均 ≥ 0.30 且两份各至少 3 个 metacell 共同检出，计入 `strong_opposite_groups`。`strong_in_same_organ=1` 表示该加严命中所在器官的其他类型中有强反向。强反向是复核提示，不能据此认定抑制关系。

`review_flag` 将匹配与强反向交叉记录。`MATCHED_NO_STRONG` 为有匹配且未见强反向，`MATCHED_STRONG` 为有匹配且有强反向。`NO_REF_NO_STRONG` 和 `NO_REF_STRONG` 为没有参考时的两种对应情况。`UNAVAILABLE` 为无法评估。非重点关系标 `REFERENCE`。没有强反向不等于所有组同向。

| `path` | 进入 `review.tsv` 的条件 |
|---|---|
| PARAMETER | G1，至少有一个原始组合满足全部 27 项 |
| RSS | 在同一条关系、同一器官、同一原始类型中，加严表达达标，且对应器官榜和合并细胞类型榜均为 `KEPT` |
| BOTH | 同时满足两条路径。若要确认两种证据来自同一个具体组合，另查 `rss_all_27` 或组别表 |
| NONE | 未符合以上路径。保留在 `robust.tsv` |

**优先查阅**采用本步的明确规则。进入任一路径且 `review_flag=MATCHED_NO_STRONG`，记为 `first_review=1`。其他为 0。这个标记只是为了缩小首先核查的范围，不判定调控真假，也不增加一个独立证据等级。每个列表内部继续沿用原 `review_order`。

`KEPT` 指原始 RSS 前 10 在第 59 步的八项对照中均保留前 10，`DROPPED` 为可比时曾跌出，`UNAVAILABLE` 为对照未齐，`NOT_LISTED` 为未列入原榜。器官榜和合并类型榜的统计范围不同，二者都是 Regulon 背景，不是单个靶基因的特异性检验。两种未知类型仅在回查 RSS 时映射为 `Unknown`。旗叶沿用第 57 步已核查的实际样本规模，不补造细胞。

## 读表和复检

- `strict_types`、`all_27_types`、`strict_rss_types` 和 `strong_opposite_types` 各按 `器官=类型` 列出组别，多个组用竖线分隔。`NONE` 为可评估但没有相应组，`NA` 为不可评估。`strict_contexts.tsv` 只列加严达标的组合。`all_27_here`、`rss_both_kept` 均针对该行组合。计关系数时按 TF 和靶基因联合去重。
- `summary.tsv` 每行对应一档。`base` 包含 `strict`，后者又包含 `all_27`。这三列不能相加。不同档位间的 TF 和靶基因也可能重复。`by_tf.tsv` 中 `edges` 为全部候选，其余计数限于重点集合。`by_group.tsv` 仅汇总 187 条重点关系，在使用 `strong_opposite` 等计数时要一起看 `comparable`。
- 64A 用 R 从第 50、58、59 步恢复结合与分组依据，按第 62 步样本统计重算逐组门槛，按全局特征重新构造 MAIN10 匹配层，核对队列检验。64B 从第 50 步名单、第 63 步全部 28 种条件记录和分组表重建等级与查阅路径。两个 R 脚本独立运行，不调用 Python 处理脚本。分别逐行核对 3 张和 7 张表的字段、顺序、数值及缺失状态。数值绝对误差小于 `2e-9`。
- 复检独立的是计算实现。本步复用了上游测序与表达数据，没有重做原始测序分析或增加生物学重复。DAP-seq 反映体外结合，metacell 共同检出不能证明同一个原始细胞中的共同表达。27 个表达设置与 96 个结合设置均复用数据，不能作为独立实验相乘计分。
