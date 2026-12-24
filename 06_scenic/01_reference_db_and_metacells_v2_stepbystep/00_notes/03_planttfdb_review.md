# 03 PlantTFDB motif 整理：审查与评估记录（scenic_v2）

- 时间：2026-11-17（北京时间）
- 审查对象：`workflow_singlecell/modules/03_planttfdb/` 的 4 个旧脚本（只读，未改动）
- 新脚本：`scripts/03_planttfdb/`；结果：`02_cistarget_db/03_planttfdb/`；作业 77500（COMPLETED，6 秒，comput8）
- 第一次尝试（作业 77497）基本是照搬旧脚本，已整体移到 `_archive/03_attempt1_job77497/`，没有删除。

## 一、这一步做什么

把 PlantTFDB v5 的水稻（Osj）motif 整理成和 CIS-BP 同一种格式：
`.cb` 矩阵文件（给 cisTarget 建库扫描用）+ `motif_annotations.tbl`（给 pySCENIC ctx 把 motif 对应到 TF）。

| 小步骤 | 做什么 | 结果 |
|---|---|---|
| 01 | 读 TF–motif 信息表、TF 目录，标证据等级 | 269 条关系 / 269 个 TF / 259 个矩阵；直接 12，跨物种转移 257；TF 目录 2,408 转录本 → 1,862 locus |
| 02 | 解析 MEME 概率矩阵，核对共用矩阵 | 269 条记录；10 个矩阵各被 2 个 TF 共用，数值一致；长度 6–27；195/259 个矩阵含概率 0 |
| 03 | 核对 MSU7 GTF 和 TSS 基因集合 | 排除 0 条；1,862 个候选 TF 全部在两套基因集合里 |
| 04 | 写 `.cb`、注释表，做一致性检查和 CIS-BP 重叠审计 | 259 个 `.cb`；269 条注释；identity 1.0 ×12，0.5 ×257 |

## 二、逐项审查结论

| # | 检查点 | 结论 | 严重程度 | 处理 |
|---|---|---|---|---|
| 1 | Gene_id 格式 | 269 条全是 `LOC_Os..g.....`，无转录本后缀、无 RAP、无非水稻 ID；Species 全是粳稻 | 无问题 | 新增格式检查，异常即报错 |
| 2 | 证据分类 | `PMID:25215497` 12 条 → rice_direct；`PlantTFDB` + `transfer from X(物种)` 257 条 → cross_species_transfer；0 条 other。来源物种：拟南芥 239、玉米 6、大麻 5、琴叶拟南芥 2、小立碗藓 2、大豆/苹果/葡萄各 1 | 无问题 | 旧版遇到未知来源记为 other 后继续；v2 改为报错 |
| 3 | “transfer from” 解析 | 旧版在 04 用正则从 Datasource_ID 再解析一次，解析失败时会静默写成 “see description” | 低 | 改为在 01 解析成 origin_gene / origin_species 两列，解析不了直接报错；本数据 257/257 成功，结果与旧版相同 |
| 4 | **orthologous_identity 编码** | 旧版：直接=1，转移=**0**。pySCENIC 0.12.1 过滤是 `identity >= --min_orthologous_identity`（默认 0），所以 0 也能进入注释；但 regulon score = NES × identity，转移 motif 支撑的 regulon 分数会被乘成 0，而且这样标记会把“证据较弱”写成“没有证据” | **中** | 改为直接=1.0、转移=0.5，与 02 CIS-BP v2（D=1.0、I=0.5）一致。默认参数下 regulon 的靶基因组成不变（过滤和合并不看 score）；只看直接证据时 ctx 加 `--min_orthologous_identity 1` |
| 5 | MEME 解析 | 旧版矩阵按 w 行连续读取，没检查 ALPHABET 和 alength；遇到空行会报错 | 低 | 新增 `ALPHABET=ACGT`（决定列顺序）和 `alength=4` 检查；读矩阵时跳过空行并核对行数等于 w。本文件解析结果与旧版逐字节一致 |
| 6 | 概率矩阵 → `.cb` | MEME 已是逐位置概率（行和 0.999999–1.000001）。逐行归一化后 ×1000，列顺序 A C G T，方向为 MEME 的 5'→3'；Cluster-Buster 自己扫双链，不需要再做反向互补 | 无问题 | 保留。259 个 `.cb` 与旧结果逐字节相同 |
| 7 | 伪计数 / 概率 0 | create_cisTarget_databases 调用 cbust 时只给 `-f 4 -c 0.0 -r 10000 -b … -t 1`，**没有传 `-p`**，所以用 cbust 默认伪计数 0.375（按计数理解）。矩阵按 1000 缩放后，伪计数只占约 0.04%，概率 0 的位置几乎等于“禁止该碱基”。PlantTFDB 195/259 个矩阵含 0（MEME 来自 DAP-seq 等，nsites 只有 20–1000）；CIS-BP 也有 737/1296 个矩阵含 0 | 中（两库同样处理，不影响一致性） | **未改，需要你决定**（见第四节）。旧做法在两库之间是一致的 |
| 8 | nsites 未使用 | 所有 motif 都等效为 1000 条序列，nsites=20 的 motif 被当成和 nsites=1000 一样可靠 | 低 | 与第 7 项一起，由你决定 |
| 9 | 共用矩阵 | 10 个 Matrix_id 各给 2 个同家族 TF（如 MP00375：LOC_Os02g41510 / LOC_Os04g43680），数值完全相同 | 无问题 | 一个 `.cb`、两条注释，与 CIS-BP 做法相同 |
| 10 | 基因集合 | 旧版只核对 `osa1_r7.all_models.gtf`（55,803）。排序库的基因来自 Step 01 的 TSS（`genes.gtf.gz`，55,986） | 低 | 新增 TSS 集合核对；269 个 motif TF 和 1,862 个候选 TF 都在，排除 0 条 |
| 11 | 注释表列 | 13 列，pySCENIC 实际读取 `#motif_id, gene_name, motif_similarity_qvalue, orthologous_identity, description`；q 值为 0（直接注释）；gene_name 为 `LOC-Os` | 无问题 | description 改为 “PlantTFDB v5.0 Osj; …”，只是说明文字 |
| 12 | 与 CIS-BP 重复 | 对每个 PlantTFDB motif，与 CIS-BP 中同一 TF 的 motif 做双链滑动比较：**12 条直接证据 motif 全部与 CIS-BP 的 D 类 motif 完全相同（距离 0）**，PMID:25215497 其实就是 CIS-BP 的 Weirauch 2014；转移类 155 条几乎相同（多为 O'Malley 2016 拟南芥 DAP-seq），17 条相似，19 条不同；66 个 TF 只有 PlantTFDB 有 motif | 中（影响下一步） | 本步只记录到 `cisbp_overlap_audit.tsv`，不删除；去不去重在合并步骤决定 |
| 13 | 多家族 locus | 7 个 locus 的不同转录本属于不同家族（如 MIKC_MADS / M-type_MADS） | 无影响 | 只在摘要里记录 |

更正：第一次尝试的记录把 PMID:25215497 写成 Franco-Zorrilla 2014，这是错的；CIS-BP 关系表显示它是 Weirauch 2014（Franco-Zorrilla 2014 是 PMID 24477691）。

## 三、与旧结果（workflow_singlecell/results/scenic_v1/03_planttfdb）对比

- 259 个 `.cb` 文件逐字节相同；motif 列表、TF 列表、1,862 候选 TF 列表、02/03 的矩阵表全部相同。
- 注释表 269 个 motif–TF 组合完全相同。改变的只有：`orthologous_identity`（0→0.5 共 257 条，1→1.0 共 12 条）和 description 文字。
- orthologous_gene_name / orthologous_species 与旧版相同。

## 四、需要你决定的问题（本步未实施）

1. **伪计数 / 缩放（第 7、8 项）**。可选：
   - A. 保持现状（×1000，等于几乎不加伪计数）：两库一致，和第一版结果可比；
   - B. 两库统一给矩阵加一个小的概率下限（例如每格 +0.01 后再归一化），让含 0 的 motif 不至于一错就判死；
   - C. PlantTFDB 按 nsites 缩放（让 cbust 的 0.375 伪计数按真实样本量起作用）：更符合 MEME 原意，但 CIS-BP 没有 nsites，两库处理会不一致。
   我的建议是 A 或 B，B 要两库一起重做 `.cb`。这会改变排序库和 ctx 结果。
2. **与 CIS-BP 重复（第 12 项）**：合并时可选“保留全部”（冗余 motif 不会导致错误，只是重复检验）或“去掉与 CIS-BP 同一 TF 完全相同的 PlantTFDB motif”（12 条直接 + 约 155 条转移）。这在下一步决定。

## 五、对 02 CIS-BP 的回头检查

- 1,296 个 `.cb`：每行和与 1000 的偏差 ≤1e-6；列顺序按表头 A/C/G/T 取，没有错位；抽查 4 个 PWM（含行和偏离最大的 0.997–1.002）×1000 后与 `.cb` 一致。
- 737 个 motif 共 9,208 个格子为 0，11,758 个格子 <0.001：和 PlantTFDB 一样受第 7 项影响，转换方式两库一致，**不需要返工**。
- 738 个 CIS-BP TF 全部在 TSS 基因集合中。
- 注释 identity：0.5 ×10,349，1.0 ×29，与 02 的设定一致。
