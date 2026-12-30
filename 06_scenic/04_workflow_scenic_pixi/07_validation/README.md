# 07_validation · 日本晴 DAP-seq 验证与候选筛选

[项目首页](../README.md) · [步骤依赖](../WORKFLOW.md#步骤依赖) · [45 峰表和信号](docs/45_dap_validation.md) · [46 证据分级](docs/46_dap_grades.md) · [47 匹配与置换](docs/47_enrichment.md) · [48 motif 与峰顶](docs/48_motif_position.md) · [49 稳健性](docs/49_robustness.md) · [50 整合与验收](docs/50_evidence_integration.md) · [51 可视化与报告](docs/51_validation_report.md) · [上游第 42 步](../06_downstream/docs/42_importance.md)

没有正式结果时，先用[第 52 步练习](../05_tests/validation/README.md)验证软件和读表方法。教学批次 `demo52` 在 `05_tests/results/` 下独立运行，切勿与正式批次合并。

正式批次完成[第 50 步](docs/50_evidence_integration.md)后，保留逐边、匹配、位置和分级原表。需要结合表达与样本设计时，另完成[第 57–60 步](../08_sample_audit/README.md)，再核对[09 的输入与生成脚本](../09_candidate_prioritization/v2/docs/inputs.md)。第 51 步的图件不是 09 的输入。

## 第 51 步 · 验证结果可视化与汇总报告

[命令和读图说明](docs/51_validation_report.md) · [51A 绘图](scripts/51_validation_plots.R) · [绘图函数](scripts/validation_panels.R) · [51B 报告](scripts/51_validation_report.py) · [独立复检](scripts/check_validation_report.py)

已有本批结果时在 `report/rice/` 打开 `report.html`，可按 TF、靶基因或 motif 查询 187 条稳健候选。报告内含明细，仅分享图件时可选 `validation.pdf` 或 `figures/` 的单图。

首次运行需准备第 47–50 步的 11 张表。依次单独执行 51A、图件复检、51B、完整复检。图 A–C 展示名单、实验覆盖和证据等级，图 D–G 展示匹配背景、双峰距离、参数敏感性及排除 TF 后的变化，图 H 展示各 TF 及其稳健候选靶基因。对应底表在 `data/`。

## 第 50 步 · 多层证据整合与最终验收

[使用说明与查询示例](docs/50_evidence_integration.md) · [整合脚本](scripts/50_integrate_evidence.py) · [只读复检](scripts/check_evidence_integration.R)

从头分析请先做第 45 步。已有第 42、45–49 步结果时，按说明单独运行整合和复检。在 `integration/rice/` 先查看 `summary.tsv` 的覆盖范围和 `by_tf.tsv` 的逐 TF 统计。

| 想核对的内容 | 文件 | 本批结果 |
| --- | --- | --- |
| 全部候选与可比实验 | `all_edges.tsv`、`assayed_edges.tsv` | 19,424 条中有 1,999 条可评估，17,425 条没有对应实验 |
| 同板信号和峰对等级 | `supported_edges.tsv`、`expanded_edges.tsv`、`priority_edges.tsv` | P1–P4 共 628 条，P1 或 P2 共 521 条，P1 有 364 条 |
| 位置与稳健性 | `motif_supported_edges.tsv`、`robust_edges.tsv`、`limited_edges.tsv` | 333 条 P1 位置命中中有 187 条在全部 96 种设置下命中，另有 4 条只能评估 64 种且全部命中 |

各表按 `TF`、`target` 两列查找，名单相互重叠。最后五列是 TF 层面的比较。稳健名单中 11 条所属 TF 的 P1 位置检验未通过，保留并标为 `tf_pos_p1_pass=0`。本模块提供体外结合和位置证据，未判定体内调控方向。

## 第 49 步 · 参数和 TF 构成对结果的影响

[第 49 步使用说明](docs/49_robustness.md)给出 96 种设置、独立命令、结果和限制。先复检原始第 46–48 步。每项工作单独处理和复检，结果位于 `robustness/rice/`。

| 任务 | 独立入口 | 优先查看 |
| --- | --- | --- |
| 49A 扫描三档位点门槛 | [处理](scripts/49_scan_thresholds.py) · [复检](scripts/check_scan_thresholds.R) | `scan/by_threshold.tsv` |
| 49B 比较命中集合与交并集 | [处理](scripts/49_parameter_grid.py) · [复检](scripts/check_parameter_grid.R) | `grid/grid.tsv`、`grid/overlap.tsv`、`grid/stability.tsv` |
| 49C 核对固定峰对的位置期望 | [处理](scripts/49_fixed_peak_chance.py) · [复检](scripts/check_fixed_peak_chance.R) | `chance/summary.tsv` |
| 49D 逐个排除 TF 及同时排除前两名 | [处理](scripts/49_leave_tf_out.py) · [复检](scripts/check_leave_tf_out.R) | `influence/background.tsv`、`influence/position.tsv` |

本批 333 条 P1 主名单中，187 条在全部 96 种设置中均命中。去掉贡献最多的两个 TF 后，P1 相对匹配背景为 2.71 倍，固定参考峰的 50 bp 命中数为位置期望的 1.86 倍。各设置共享数据，不能把命中频次视作独立实验次数。原始等级保持不变。

## 第 48 步 · 预测位点是否靠近两个峰顶

[第 48 步使用说明](docs/48_motif_position.md)给出输入、坐标、命令、统计限制和本批结果。分别执行各项处理和只读复检。结果位于 `motif_position/rice/`。

| 任务 | 独立入口 | 优先查看 |
| --- | --- | --- |
| 48A 按每条边的 motif 扫描启动子 | [处理](scripts/48_scan_motifs.py) · [复检](scripts/check_motif_sites.R) | `scan/scans.tsv`、`scan/sites.tsv` |
| 48B 比较同一位点与两个峰顶 | [处理](scripts/48_summit_positions.py) · [复检](scripts/check_summit_positions.R) | `position/by_grade.tsv`、`position/by_edge.tsv` |
| 48C 固定一对参考峰检验位置集中 | [处理](scripts/48_test_centrality.py) · [复检](scripts/check_centrality.R) | `centrality/summary.tsv`、`centrality/by_tf.tsv` |

在本批 628 条关系中，539 条在同等级跨板峰对中有同一完整位点距两个峰顶都不超过 50 bp。P1 为 333/364，P1+P2 为 459/521。每条 P1 预先固定一对参考峰时为 322/364，峰内均匀位置模型期望 170.40 条。TF–motif 配对全部为 C 级，位置一致性不改变原有证据等级。

## 第 47 步 · 与表达和启动子相近的背景比较

[第 47 步完整命令和结果](docs/47_enrichment.md)从全部具备跨板比较条件的候选出发。匹配时不读结合结果。输出目录为 `enrichment/rice/`，每项分别处理和复检。

| 任务 | 独立入口 | 优先查看 |
| --- | --- | --- |
| 47A 匹配非候选背景 | [处理](scripts/47_match_background.R) · [复检](scripts/check_background_match.py) | `match/coverage.tsv`、`match/balance.tsv` |
| 47B 核对候选与背景的峰和信号 | [处理](scripts/47_score_background.py) · [复检](scripts/check_background_dap.py) | `score/by_gene.tsv` |
| 47C 每个 TF 组内置换 10,000 次 | [处理](scripts/47_permute.R) · [复检](scripts/check_enrichment.R) | `permute/by_tf.tsv`、`permute/summary.tsv` |

本批 8 个 TF 的 1,545 条候选中，1,541 条匹配到 6,139 个背景配对。P1 原有 364 条，匹配后 363 条，约为仅背景期望的 3.75 倍。7 个 TF 的 P1 结果达到本步 BH 校正标准。未匹配的 4 条保留在表内。各 TF 可共享背景，汇总不计算合并 P 值。

## 第 46 步 · 从多样本支持的关系中筛选

已有第 45 步的峰和同板信号结果时，先看[第 46 步使用说明](docs/46_dap_grades.md)。[处理脚本](scripts/46_grade_dap.py)逐对比较跨板原峰和信号。[独立复检](scripts/check_dap_grades.R)从原始 narrowPeak 与全部启动子重建峰顶归属。两项分开运行。

| 在 `evidence/rice/` 查看 | 本批结果 |
| --- | --- |
| `graded_edges.tsv`、`peak_pairs.tsv` | 628 条关系和 1,481 对原峰，可追溯到 GSM 和原始行号 |
| `priority.tsv` | 364 条 P1，两个峰顶均唯一归属且相互支持，两份实验都超过本板最高对照 |
| `expanded.tsv` | 521 条 P1 或 P2，含优先集。两份实验均高于本板中位数 |
| `by_grade.tsv`、`by_tf.tsv` | 分级数量、各 TF 的样本覆盖与入选数。另有 101 条 P3 和 6 条 P4 保留待核 |

P1–P4 只表示本项目对体外结合证据的筛选优先级。它与第 20 步的 TF–motif 分级分开记录。

## 第 45 步 · 确认候选启动子的结合证据

**哪一条候选关系有同一个 TF 的体外结合证据？** 本步以第 42 步的全部非自身关系为分母，逐条检查靶基因第 18 步启动子。只按已核实的 MSU7 编号连接，不用同家族 TF 替代没有实验的 TF，不用表达相关性补证据。

### 先选任务

在含 `pixi.toml` 的项目根目录一次运行一条命令。已有结果直接复检，复检不会重跑处理。第 43、44 步的排序和示例基因对不参与筛选。

| 需要做什么 | 命令和脚本 | 先看哪一项 |
| --- | --- | --- |
| 核对冷响应表的起点 | [坐标核对](docs/45_dap_validation.md#冷响应坐标) · [Python](scripts/check_cold_coordinates.py) | 当前 MSU7 组装能否还原峰表第 7 列的序列 |
| 从已有峰表验证 | [处理](docs/45_dap_validation.md#处理) · [Python](scripts/45_validate_dap.py) | `dap/rice/by_source.tsv` |
| 复核全部关系 | [独立复检](docs/45_dap_validation.md#独立复检) · [R](scripts/check_dap_validation.R) | 末行 `PASS  45  edges` |
| 另查同板背景 | [信号核对](docs/45_dap_validation.md#同板信号核对) · [处理](scripts/45_control_signal.py) · [复检](scripts/check_control_signal.py) | `signal/rice/by_edge.tsv` 及复检末行 |
| 单项投递计算节点 | [Slurm](docs/45_dap_validation.md#提交到-slurm) | 作业退出码和相应日志 |

### 读表顺序

1. 在 `by_source.tsv` 看实验覆盖，先把 `NO_ASSAY` 和 `OUT_OF_SCOPE` 单列。没有可比实验的关系不能记为未命中。
2. 在 `by_tf.tsv` 比较同一个 TF 的候选命中率与表达背景。校正后的 P 值是 TF 层面的探索性统计。
3. 在 `edges.tsv` 按 `TF` 和 `target` 查一条关系。`SUMMIT_MULTI` 只说明至少两个 GSM 的峰顶落入同一启动子。继续看 `shared_region` 与 `unique_summit`。
4. 在 `hits.tsv` 查每条相交的原峰，用 `sample_id` 到 `assays.tsv` 找原始文件、板号及对照。没有交集的边仍在 `edges.tsv`。
5. 如果做了可选信号核对，在 `signal/rice/by_sample.tsv` 看整个启动子范围的实验值及同板对照值。信号与峰来自同批测序，不额外累计为一次验证。

### 本批次的复核范围

| 数据来源 | 匹配 TF | 可评估关系 | 观察结果 |
| --- | ---: | ---: | --- |
| GSE299004 | 9 | 1,878 | 1,022 条有峰顶，33 条仅区间相交，823 条未见交集 |
| GSE266156 | 0 | 0 | 两个样本的 TF 均为 OsWRKY11，本网络没有该 TF 的非自身边 |
| GSE207402 | 0 | 0 | 三个 OsBZIP 均不在本网络的调控子中 |
| 冷响应新测表 | 4 | 121 | 95 条区间相交，26 条未见交集。作者筛峰用过 motif 条件，单列为补充 |
| 没有匹配实验 | 127 | 0 | 17,425 条保留为 `NO_ASSAY` |

本批共 140 个调控子、19,424 条非自身边，1,999 条有匹配 TF 的实验。GSE299004 中的峰顶命中率为 **1,022 / 1,878 = 54.42%**。不可把未覆盖关系放入命中率分母，也不可将冷响应区间重叠与峰顶汇总成同一证据等级。若换一批候选关系，这些数量应随之变化。

本步只核对已经公开的 DAP-seq 峰和信号。体外结合不能证明体内结合、激活或抑制方向，也不能区分细胞类型。到这里停止。
