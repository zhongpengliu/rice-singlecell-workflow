# 04 合并 CIS-BP + PlantTFDB motif 参考：审查与评估记录（scenic_v2）

- 时间：2026-11-17（北京时间）
- 审查对象：`workflow_singlecell/modules/04_combined/` 的 4 个旧脚本（只读，未改动）
- 新脚本：`scripts/04_combined/`；结果：`02_cistarget_db/04_combined/{01_sources,02_matrices,03_final,04_validation}`
- 第 1 次：作业 77501（只按 8 位完全相同合并），结果和脚本已移到 `_archive/04_attempt1_job77501/`（未删除；本文件当时的版本存为其中的 `04_combined_review_attempt1.md`）
- **当前版本：作业 77502**（你选的选项 B，见第六节），COMPLETED，1 分 4 秒，comput8，验证全部通过
- `scripts/config.yaml` 新增 4 个输出键 combined_sources / combined_matrices / combined_final / combined_validation（备份 `scripts/config.yaml.bak_before_04`）；77502 前又在 inputs 下新增 `combined_reference: …/02_cistarget_db/04_combined/03_final`（备份 `scripts/config.yaml.bak_before_04b`）

> 第一至五节是第 1 次（77501）的审查记录，数字是 77501 的；当前结果的数字见第六节。

## 一、这一步做什么

把两套 motif 合成一套参考，供下一步 create_cisTarget_databases 建排序库、pySCENIC ctx 做注释：
`03_final/motifs_cb_format/*.cb` + `motifs_list.txt` + `motif_annotations.tbl` + TF 列表。

| 小步骤 | 做什么 | 结果 |
|---|---|---|
| 01 | 逐项核对两库 final | CIS-BP 1,296 motif / 10,378 注释 / 738 TF；PlantTFDB 259 / 269 / 269；ID 不撞名 |
| 02 | 正向+反向互补比较，**数值完全相同**的矩阵合成一个 | 1,555 → 1,403 个唯一矩阵；跨库等价组 147，CIS-BP 内部重复组 5 |
| 03 | 写合并 .cb、注释、列表 | 10,647 条来源注释 → 10,498 条唯一 motif–TF；804 个有 motif 的 TF；GRN 候选 TF 1,892 |
| 04 | 独立验证 + pySCENIC 自带函数读取 | 全部通过；pySCENIC 读到 10,498 条 / 804 TF / 1,403 motif；D-only 阈值下 41 条 / 27 TF |

## 二、主流程决定（已记录）

矩阵按原样使用，**不加概率下限**（1000 缩放、无 pseudocount，与 02/03 一致）。加下限的版本以后单独做敏感性分析，不影响本次结果。

## 三、逐项审查结论

| # | 检查点 | 结论 | 严重程度 | 处理 |
|---|---|---|---|---|
| 1 | motif ID 唯一性 / 撞名 | 来源 ID 带 CISBP_ / PlantTFDB_ 前缀，0 撞名；合并 ID = `RiceCombined_` + 标准矩阵 SHA-256 前 16 位，旧版已有碰撞检查 | 无问题 | 01 新增显式撞名检查 |
| 2 | 完全相同矩阵合并 | 归一化后 8 位小数完全相同（含反向互补）才合并。数值相同 → Cluster-Buster 打分相同 → 排序库是两列一样的数据，所以合并不损失信息；全部 motif–TF 注释挂到合并 motif 上 | 无问题 | 保留旧规则 |
| 3 | 方向 | 合并 .cb 取正向/反向互补中字典序小的那个，可能与来源方向相反。Cluster-Buster 扫双链，打分不变 | 低（只影响以后画 logo） | 来源清单新增 source_orientations 列 |
| 4 | **“完全相同”太严格** | 12 条水稻直接证据 motif 与 CIS-BP D 类 motif 本是同一个矩阵，只是两库存的小数位数不同（逐格差 < 1e-4），8 位规则没把它们合并；同类“只差舍入”的共 39 个 PlantTFDB motif | 低–中 | **未改，需要你决定**（第五节第 1 项）。舍入精度敏感性：6 位 1,401、5 位 1,382、4 位 1,361 个唯一矩阵 |
| 5 | 注释合并 | 同一合并 motif + 同一 TF 只留一行：identity 取最大、q 值取最小，来源名 / 来源 motif / description 拼接保留；不同 TF 的注释全部保留；无重复 motif–TF | 无问题 | 保留；identity 统一写成 1.0 / 0.5（旧版写 1 / 0.5，值相同） |
| 6 | identity 是否保住 | 合并后只有 1.0（41 条）和 0.5（10,457 条）；跨库同一 motif–TF 的 122 条两边证据等级都相同，没有发生“取最大值改变等级” | 无问题 | 04 新增验证：每条来源关系都在，identity 不下降 |
| 7 | 列表一致性 | motifs_list、.cb 文件名、.cb 表头、注释表、manifest 五者一致（create_cisTarget_databases 按文件名找 motif，ctx 按 motif ID 对注释） | 无问题 | 新增表头 = 文件名检查 |
| 8 | 矩阵有没有被改动 | 旧版没有往返检查 | 低 | 04 新增：每个来源 .cb 与所属合并 .cb 逐格比较，最大差 1.5e-8 |
| 9 | TF 列表 | 有 motif 的 TF 804 个（只有 CIS-BP 535、两库都有 203、只有 PlantTFDB 66）；GRN 候选 TF 1,892 = 804 ∪ PlantTFDB 全部 1,862 个 TF。没有 motif 的候选 TF 可以进 GRNBoost2，但 ctx 时自然被去掉 | 无问题 | 新增检查：1,892 个全部在 TSS 基因集合中 |
| 10 | pySCENIC 能否读取 | 旧版没测 | 低 | slurm 里用 0.12.1 容器的 `load_motif_annotations` 直接读：默认阈值 10,498 条；`--min_orthologous_identity 1` 时 41 条 / 27 TF |
| 11 | 冗余 motif 对 ctx 的影响 | ctx 对每个模块算 NES =（该 motif 的 AUC − 全部 motif AUC 均值）/ 标准差。重复 motif 只略微改变这个均值/标准差（约 40/1,403 ≈ 3%）；同一 TF 的多个 motif 最后合并成一个 regulon（靶基因取并集），几乎相同的 motif 给出几乎相同的靶基因，不会多出 regulon | 低 | 只记录 |

和旧结果比 identity 变化很大，但这是 02/03 的决定，不是这一步改的：旧版 CIS-BP 一律写 1（10,322 条现为 0.5），PlantTFDB 转移写 0（135 条现为 0.5）。

## 四、与旧结果（workflow_singlecell/results/scenic_v1/04_combined）对比

- 1,403 个合并 .cb 文件名和内容逐字节相同；来源→合并 motif 对照（含方向）完全相同。
- motifs_list、motif_supported_TF_list（804）、all_candidate_TF_list（1,892）完全相同。
- 注释表 10,498 个 motif–TF 组合完全相同。改变的只有 orthologous_identity（见上）和 269 条含 PlantTFDB 的 description 文字。

## 五、当时需要你决定的问题（已决定：选项 B，见第六节）

**1. 近似重复的 PlantTFDB motif 要不要去掉**

情景：PlantTFDB motif 没有被完全合并，但它注释的每个 TF 在 CIS-BP 里都有一个几乎相同的 motif（双链滑动对齐，平均绝对差 < 0.02）。明细见 `02_matrices/02_near_duplicate_scenario.tsv`。

- 会去掉 41 个 motif（1,403 → 1,362）、43 条注释，涉及 43 个 TF；
- 没有任何 TF 失去全部 motif；没有 TF 证据等级下降（12 条是 1.0 对 1.0，31 条是 0.5 对 0.5）；
- 41 个里有 39 个与 CIS-BP 只差舍入（逐格差 < 1e-4），本质是同一个矩阵；剩下 2 个是真的近似（MP00221 逐格最大差 0.06；MP00672 与 CIS-BP M11794 长度不同）。

| 选项 | 好处 | 坏处 |
|---|---|---|
| A. 全部保留（当前） | 与第一版完全可比；不丢任何来源 | 约 40 列几乎重复的排序数据，NES 背景略偏、多算一些 |
| B. 只合并“只差舍入”的 39 个（逐格差 < 1e-4 视为相同，注释照样合并保留） | 是现有“完全相同才合并”规则的自然延伸，不丢注释、不丢 TF | 1,403 → 1,364，与第一版结果不再逐字节可比 |
| C. 去掉全部 41 个 | 冗余最少 | 那 2 个并不完全相同的 motif 会被丢掉 |

**建议 B**：这 39 个本来就是同一个矩阵，按同一规则合并最一致，注释一条都不丢；那 2 个真近似的保留。如果更看重与第一版可比，选 A 也没问题，影响很小。

**2. 加概率下限的敏感性分析**：已按你的决定放到以后；到时需要把 02/03/04 的 .cb 一起重做一份（另起输出目录）。

## 六、你的决定：选项 B（作业 77502，当前结果）

**规则**：PlantTFDB motif 如果与某个注释到同一 TF 的 CIS-BP motif 长度相同、逐格差 < 1e-4（正向或反向互补），就视为同一个矩阵并入那个 CIS-BP 组；MP00221、MP00672 不满足（差 0.06 / 长度不同），保留为独立 motif。motif–TF 注释全部保留，同一 motif + TF 合并时 identity 取最大、q 值取最小（与完全相同组规则一样）。

**代表矩阵选 CIS-BP**：CIS-BP 原始数据精度更高，PlantTFDB 的 MEME 文件只有 6 位小数，差异就是这个舍入造成的。所以并入后合并 .cb 与 ID 就是原 CIS-BP 组的，内容不变（与 77501 的对应 .cb 逐字节相同）。

**改动（最小化，中文注释）**：
- `02_compare…py`：在完全相同分组之后加“1b. v2 用户决定（选项 B）”块。并入时如果有多个 CIS-BP 候选，取差最小的，再按 ID 排序；对照表新增 `merge_rule`（exact_8dp / tolerance_1e-4_into_CISBP）和 `max_cell_diff_to_representative` 两列；新文件 `02_matrices/02_tolerance_merges.tsv`；近似重复情景改为统计“选项 B 之后剩余”的部分。
- `03_build…py`：manifest 新增 `merge_rules` 列，summary 报告容差合并数。
- `04_validate…py`：往返检查的阈值，完全相同组仍是 1e-6，容差组是 1e-4，两类分开报告最大差。
- `01` 和 slurm 不变。

**结果（77502 vs 77501）**

| 项目 | 77501 | 77502 | 说明 |
|---|---|---|---|
| 唯一 motif / .cb | 1,403 | **1,363** | 40 个 PlantTFDB motif 并入 CIS-BP |
| 跨库等价组 | 147 | 187 | +40 |
| 唯一 motif–TF | 10,498 | **10,456** | −42（见下） |
| 来源 motif–TF（全部可追踪） | 10,647 | 10,647 | 一条不丢 |
| 有 motif 的 TF | 804 | 804 | TF 集合完全相同 |
| identity 1.0 / 0.5 | 41 / 10,457 | 29 / 10,427 | 重复行合并了；没有任何 TF 的最高等级改变 |
| pySCENIC 默认读取 | 10,498 / 804 / 1,403 | 10,456 / 804 / 1,363 | |
| D-only（identity ≥ 1） | 41 条 / 27 TF | 29 条 / 27 TF | TF 数不变 |
| 剩余近似重复情景 | 41 | 2（MP00221、MP00672） | 只记录 |

- **为什么是 40 个，不是预计的 39 个**：多出的是 MP00627。它与 CIS-BP M02439 逐格最大差 8.4e-7（两者都转移自 PK06182.1），注释到 2 个 TF：LOC-Os01g19970（CIS-BP M02439 也注释了）和 LOC-Os03g19120（CIS-BP 没有）。第五节的情景要求“每个 TF 都在 CIS-BP 有近似 motif”，所以没算它；选项 B 的规则是“同一个矩阵 + 至少一个共同 TF”，所以并入。LOC-Os03g19120 的注释照样保留，现在挂在同一个矩阵的合并 motif 上，什么都没丢。这与“完全相同组”的处理一致（等价组本来就把不同 TF 的注释挂在同一 motif 上）。
- **为什么 motif–TF 少了 42 条**：40 个被并入的 motif 原有 43 条 motif–TF；其中 42 条的 TF 已经在 CIS-BP motif 上，就并成同一行（两库来源都记录在 motif_name / description 和 `source_motif_TF_relationships.tsv` 里）；剩下 1 条（MP00627 → LOC-Os03g19120）成为合并 motif 上的新一行。43 − 1 = 42。
- **identity**：被并入的配对两边证据等级相同（12 条是 1.0 对 1.0，水稻直接证据与 CIS-BP D 类；其余是 0.5 对 0.5），所以 “identity 不一致取最大”= 0 条。1.0 从 41 条变 29 条，只是重复行合并了；27 个 D-only TF 一个不少。
- **TF**：42 个 TF 各少一个 motif ID（原来是同一矩阵的两份拷贝，现在一份），762 个不变；没有 TF 失去全部 motif；最高证据等级改变 0 个。
- **其它不变**：两次共有的 1,363 个 .cb 逐字节相同；被去掉的 40 个都是 77501 里只含 1 个 PlantTFDB motif 的组；变了合并 ID 的来源 motif 正好是这 40 个。
- **验证**：通过。完全相同组最大逐格差 1.5e-8；容差组最大 1.4e-6（远小于 1e-4，所以实际差异都在 1e-6 量级）；.cb 行和约 1000，表头与文件名一致；全部 1,892 个候选 TF 都在 TSS 集合中。
- 舍入精度敏感性（只记录，不执行）：如果改成按 4 位小数取整再判断相同，会是 1,361 个，比当前少 2 个（没有逐个核对是哪 2 个）；不影响结论。

**下游引用**：`config.yaml` 的 `inputs.combined_reference` 指向 `02_cistarget_db/04_combined/03_final`（现在就是 77502 的结果）。

## 七、模块化改造（用户决定；测试作业 77503；正式结果仍是 77502）

**目的**：来源不再写死 CIS-BP / PlantTFDB，而是写成 `config.yaml` 里的 `motif_sources` 列表。以后加数据库只需两步：做一个新的来源模块，再在列表里加一条。

**改了什么**
- 脚本改名，按列表循环：`01_check_motif_sources.py`、`02_compare_motif_sources.py`、`03_build_combined_reference.py`、`04_validate_combined_reference.py`；新增共用的 `motif_sources.py`（读取并检查配置）和 `README.md`（标准输出约定、怎样加新库）。
- 选项 B 一般化为按 rank 合并：组内最高优先级是 r，就只并入 rank < r 的来源；代表矩阵用高优先级那一组；有多个候选时，先取每格差最小的，再按 (rank, ID) 排序。新增一个保护条件：与代表矩阵的每格差也必须 < 容差，防止来源多了以后链式合并越走越远。只有 2 个来源时，这条不改变任何结果（实际最大差 1.4e-6）。
- 数值参数放进 `parameters.combined`（round_digits 8、tolerance 1e-4、near_threshold 0.02）。
- slurm 可以换配置和脚本目录（`--export=ALL,CONFIG=…,SCRIPTS_DIR=…`），方便测试；摘要和报告的路径从 config 读取。
- 04-1 新增要求：每个来源都要有 `motif_TF_relationships.tsv`（来源追踪用）。04-4 新增检查：追踪表里的来源 = 配置里的来源。
- 用 3 个来源的模拟数据测试过：第 3 个来源能按 rank 并入 PlantTFDB 组。

**测试运行**：作业 77503（Fast，1 分 28 秒，comput8），输出在 `_scratch/04_modular_test/out/`。正式的 `02_cistarget_db/04_combined/` 没有动。

**与 77502 的比较**
- `03_final`：1,363 个 .cb 内容完全相同；`motif_annotations.tbl`、`motifs_list.txt`、`motif_supported_TF_list.txt`、`all_candidate_TF_list.txt`、`source_motif_TF_relationships.tsv`、`source_motif_to_combined_motif.tsv`、`summary.txt` 都逐字节相同。
- 唯一不同：`motif_source_manifest.tsv` 的 `output_cb` 列写的是 .cb 的绝对路径，测试版指向 `_scratch`；把路径换回正式目录后逐字节相同。
- 其他小步骤：`01_source_*.tsv` 和 `02_motif_equivalence / 02_combined_matrices / 02_equivalent_groups` 都逐字节相同。只有文字或列名改成了通用写法，数字全部相同：
  - 01 / 02 的摘要文字（例如“两库”改为“来源之间”，并多了“并入 CIS-BP：40”和“来源优先级”两行）；
  - `02_tolerance_merges.tsv` 的列名改为 merged_motif_id / representative_motif，并新增 representative_source 列；
  - `02_near_duplicate_scenario.tsv` 的列名改为 motif_id / own_identity / best_higher_rank_*，并新增 source_key 列，内容相同；
  - validation_report 相同。
- pySCENIC 读取结果相同：10,456 条 / 804 个 TF / 1,363 个 motif；D-only 29 条 / 27 个 TF。

**结论**：结果没有变，所以改造后的脚本已作为正式版。
- 改造前的脚本移到 `_archive/04_scripts_before_modular/scripts_04_combined/`（只移动，没有删除）。
- `config.yaml` 修改前备份为 `scripts/config.yaml.bak_before_04modular_05`。
- 正式输出仍是 77502 的结果。

**附带发现（低，未改）**：Python csv 默认用 CRLF 换行，所以 04 的 TSV 和 .tbl 都是 CRLF（.cb 是 LF）。pySCENIC 和 pandas 读取正常（已验证）。为了保持与 77502 逐字节可比，没有改。
