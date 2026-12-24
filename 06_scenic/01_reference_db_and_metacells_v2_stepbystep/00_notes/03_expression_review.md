# 03 表达矩阵（metacell）：审查与评估记录（scenic_v2）

- 时间：2026-11-17（北京时间）
- 状态：**完成，验证通过**（正式作业 77517，见第九节）。决定见第八节。
- 审查对象（只读）：旧流程 `workflow_singlecell/modules/06_metacells/{01_prepare_metacells.R, makeMetaCells.R, prepare_metacells.slurm, README.md}`、`config.yaml`、旧结果 `results/scenic_v1/06_metacells/`（作业 77148）；更早的 `scenic_reproduce/scripts/metacell_steps/`（与旧流程只差路径写法）；作者代码 `author_code/.../09.Construction_gene_regulatory_networks_with_PySCENIC.sh`；Step14 的 `Step14_Merge_replicates_by_tissue_parallel.R`。
- 原始输入（只读）：`results/analysis_2026/step14_merge_replicates_author_arc_raw/annotated_list.rds`（4.7 GB）。
- 只读检查作业：77510（Fast，2 CPU，3 分钟），脚本和输出在 `_scratch/03_expression_inspect/`（`inspect03.R`、`inspect_77510.out`、`organ_celltype_stats.tsv`）。

## 一、这一步做什么

pySCENIC 的第一步 GRN（GRNBoost2）要一个“样本 × 基因”的表达矩阵，看 TF 和靶基因是不是一起变化。单细胞太稀疏（每个细胞中位数只检出 500–3,000 个基因），所以先把**同一器官、同一细胞类型里相似的几十个细胞合成一个 metacell**，把它们的 counts 加起来，再交给 GRN。

这一步的产物：metacell 表达矩阵（loom）、每个 metacell 的元数据（器官、细胞类型、重复、细胞数）、细胞 → metacell 对照表、GRN 用的 TF 列表。后面的 ctx 和 AUCell 也用同一个 loom。

## 二、数据事实（这次实查）

1. `annotated_list.rds` 是 8 个器官的 Seurat 5 对象列表：Culm、Flag_Leaf、Leaf、Root、SAM、Tiller_Bud、SP、Spikelet，共 **115,395 个细胞、56 个器官 × 细胞类型组**（与 00 记录一致）。
2. 每个对象有 RNA（Assay5）和 SCT 两个 assay，**默认 assay 是 SCT**。
   - RNA `counts` 已经 JoinLayers 成一层，是 **整数 counts**（非整数 0 个）；
   - RNA `data` 是 LogNormalize（每个细胞 expm1 后合计正好 10,000）；
   - 降维只有 `pca`（50 维，在 SCT 上算的，两个重复合并后**没有做 Harmony 等批次校正**）和 `umap`。
3. 基因：RNA 有 55,986 个基因 = 55,801 个 `LOC-Os…`（Seurat 读入时把下划线改成了连字符）+ 185 个 ChrSy/ChrUn fgenesh 基因。**与排序库的 55,986 个基因完全一致（100%）**，不需要任何 ID 转换。
4. TF：04 的 1,892 个 GRN 候选 TF、804 个有 motif 的 TF 全部在表达对象的基因里（每个器官都是）。
5. 元数据列：细胞类型 `cell_type`（作者注释）；重复 `sample`（如 `Root_Rep1`）和 `replicate`；器官 `analysis_group`/`tissue`。
6. 各组细胞数（完整表见 `organ_celltype_stats.tsv`）：
   - 最小的组：Tiller_Bud Bud_axis 171（91 + 80）、Leaf Parenchyma_cell 210、Flag_Leaf Fiber 245（91 + 154）、Leaf Fiber 280、Tiller_Bud Shoot_apical_meristem 304、Spikelet Vascular_cylinder 323。
   - 最大的组：Leaf Mesophyll 9,448、Root Epidermis 8,489、Culm Vascular_cylinder 6,495。
   - **重复之间组成不平衡**：例如 Root Epidermis 6,625 vs 1,864，Root Cortex 803 vs 1,930，epidermis_near_root_hair 1,683 vs 3,325。
7. **测序深度差别很大**（每个细胞的中位 UMI）：SAM 3,900–6,650（Guard_cell 6,654、Proliferating_cell 6,251），Spikelet 1,400–2,160；Spikelet 每个细胞中位只检出 **500–720 个基因**，Culm/Flag_Leaf/SP 约 1,000–1,300，SAM 约 2,000–3,000。

## 三、旧流程逐项审查

| # | 检查点 | 旧版做法 | 评估 |
|---|---|---|---|
| 1 | 分组 | 每个**器官整体**聚类，不分细胞类型 | 与 v2 约定（器官 × 细胞类型内）不符；metacell 可能跨细胞类型混合。旧版没保存细胞 → metacell 成员表，现在无法核查混合程度 |
| 2 | 聚类方法 | `FindNeighbors(pca 1:20, k=15)` + `FindClusters(resolution=50)`，每个簇就是一个 metacell | 用 Louvain 超高分辨率“凑”小簇，簇大小不受控制（旧结果 10–136 个细胞，中位 39）；簇大小随器官大小变化 |
| 3 | 小簇 | 少于 10 个细胞的簇**直接丢弃** | 丢了 1,306 个细胞（115,395 → 114,089）；按器官 × 细胞类型做时，小组会丢得更多 |
| 4 | 重复 | 两个重复混在一起聚类；PCA 没有批次校正 | 能用，但一个 metacell 可能混有两个重复的细胞，后面无法按重复检查 regulon 是否可重复 |
| 5 | 聚合 | RNA counts 求和 | 正确（counts 是整数原始值） |
| 6 | **标准化** | **没有**：loom 里直接是求和后的原始 counts | **主要问题**。metacell 细胞数差 13 倍，器官之间每细胞深度又差 2–4 倍，所以各 metacell 总 counts 相差可达几十倍。GRNBoost2 以靶基因表达为回归目标，未标准化时 TF 与靶基因会因为“总量一起变大”而显得相关，产生大量假边。AUCell 只看每个 metacell 内部的基因排序，不受影响；受影响的是 GRN |
| 7 | 基因过滤 | 至少在 5 个 metacell 中检出（占 2,714 个的 0.18%）且在排序库中 → 34,438 个基因 | 非常宽松。只在极少数 metacell 中出现的基因，GRN 中基本是噪声，也拖慢 GRN；但另一方面，小细胞类型的特异基因需要保护，不能简单提高全局阈值 |
| 8 | TF 列表 | 有 motif 的 TF ∩ 表达基因 = 793 个 | 没有 motif 的 TF 不进 GRN，它们解释的表达变化会被“算到”有 motif 的 TF 头上。04 已准备 1,892 个候选 TF，就是为这里准备的 |
| 9 | 随机性 | FindClusters 默认 random.seed=0，可重复；未显式设 seed | 可重复，但应显式写在 config 里 |
| 10 | 输出 | SCopeLoomR `build_loom`，行属性 `Gene`、列属性 `CellID`；另存 counts RDS、metadata CSV | 格式正确，pySCENIC 0.12.1 能读（旧 GRN 成功运行）；但 metadata 只有 metacell 名和细胞数，没有器官/细胞类型/重复列，也没有成员表 |
| 11 | 资源 | Low 分区 7 天，150G，3 CPU；实际 5.5 分钟 | 申请过大，可改 Normal/Fast |

作者原文（09 号脚本）是在**单细胞** counts loom 上直接跑 pySCENIC，ctx 还加了 `--no_pruning`，没有 metacell。所以 metacell 是我们自己的设计，参数不受原文约束。

## 四、发现的问题汇总

1. 旧 loom 是**未标准化的原始求和 counts**，GRN 受 metacell 大小和器官测序深度的混杂（最重要）。
2. 旧 metacell 在器官层面构建，可能跨细胞类型；没有成员表，无法追溯。
3. 小簇直接丢弃（1,306 个细胞），改成按细胞类型分组后会更严重，必须改成“并入最近的 metacell”。
4. 重复之间组成不平衡，PCA 没有批次校正；混合重复会让 metacell 同时带有批次差异。
5. 基因过滤阈值（≥ 5 个 metacell）过宽。
6. TF 列表只用了有 motif 的 TF。
7. 元数据不完整，没有器官/细胞类型/重复，后面按组汇总 AUCell 时只能靠名字前缀拆。
8. 小提示：Spikelet 每细胞只检出约 600 个基因，它的 metacell 会比其他器官稀疏，解释 Spikelet 的 regulon 时要更谨慎（这是数据本身的情况，不是流程问题）。

## 五、需要你决定的问题（每项给出选项和我的建议）

**D1 metacell 怎么做**
- A. 旧方法：每个组内 FindClusters(resolution=50)，簇 = metacell。大小不受控，组越小越难调。
- B. **k-means 划分（建议）**：每个组内在 PCA 1:20 上做 k-means，k = 组内细胞数 ÷ 目标大小（四舍五入，至少 1），seed 42、nstart 10。每个细胞只属于一个 metacell；少于 10 个细胞的 metacell 不丢弃，把细胞并到最近的 metacell。大小比较均匀，成员表清楚，AUCell 结果可以映射回细胞。
- C. hdWGCNA `MetacellsByGroups`（已装；作者在 hdWGCNA 分析里用）：kNN 取 k 个近邻，metacell 之间允许共享细胞。样本不独立，同一细胞重复计入，不适合 GRN。

**D2 重复怎么处理**
- A. **在“器官 × 细胞类型 × 重复”内做 metacell（建议）**：一个 metacell 只含同一重复的细胞，不把批次差异揉进 metacell；以后可以检查 regulon 活性在两个重复中是否一致。代价：最小组 Bud_axis 每个重复只有 80–91 个细胞（目标 30 时各约 3 个 metacell）。
- B. 器官 × 细胞类型内混合两个重复。metacell 数一样，但可能跨批次。

**D3 metacell 目标大小**
- 20：约 5,770 个 metacell，更稀疏；
- **30（建议）**：约 3,850 个，接近旧版中位 39，最小组每个重复约 3 个；
- 50：约 2,300 个，更平滑，但小组只剩 1–2 个。

**D4 标准化（影响 GRN 最大的一项）**
- A. 旧方法：原始求和 counts。
- B. **log1p(CP10k)（建议）**：每个 metacell 用全部基因的总 counts 归一到 10,000，再 log1p。消除 metacell 大小和深度差异，与 RNA `data` 层的做法一致。AUCell 只看 metacell 内部排序，A 和 B 的 AUCell 结果完全相同。原始求和 counts 另存一份 RDS，不丢信息。
- C. 只归一（CP10k）不取 log：GRNBoost2 用平方误差，高表达基因的权重会特别大。

**D5 基因过滤**
- A. 旧方法：≥ 5 个 metacell 检出（约 3.4 万个基因）。
- B. 全局 ≥ 1% 的 metacell 检出（约 38 个）：更干净，但会去掉小细胞类型的特异基因。
- C. **B 或者“在至少一个器官 × 细胞类型组里，≥ 50% 的 metacell 检出”（建议）**：去掉全局稀有的噪声基因，同时保住小组的标志基因。实际保留多少基因由脚本先报告，你看过再进 GRN。
- 三种都只保留排序库里有的基因（实测 100% 都在）。

**D6 GRN 的 TF 列表**
- A. 旧方法：只用有 motif 的 TF（804 个中表达的）。
- B. **用 04 的 1,892 个候选 TF 中表达的（建议）**：没有 motif 的 TF 也参与竞争，减少把它们的作用错算给有 motif 的 TF；它们在 ctx 时自然会被去掉。代价：GRN 时间约增加 1–2 倍（旧版 793 个 TF、2,714 个 metacell 用 47 分钟；估计 1,892 个 TF、约 3,850 个 metacell 需要 2–3 小时，在 Normal 12 小时内）。

**D7 “unknown” 细胞类型**（SP-unknown 813 个、Seed-unknown 1,133 个）
- A. **保留进 GRN（建议）**，但解释结果时单独标注；
- B. 去掉。

**不需要你决定、我按下面做的（如有意见请说）**
- 所有 56 个组都 ≥ 171 个细胞，不设额外的组过滤；全部 metacell 合在一起跑一个 GRN（不按器官或细胞类型分开跑：小组只有几个 metacell，单独跑 GRN 不可行）。注意 Root 占约 27% 的细胞，全局 GRN 会偏向根；需要的话以后可以做“每组 metacell 数封顶”的敏感性分析。
- PCA 用 Step14 已有的器官级 `pca` 1:20（与旧版相同），不在每组重算。
- 所有随机步骤 seed 42，写进 config；记录 sessionInfo。

## 六、v2 方案草稿（按上面的建议）

（以下是决定前的草稿说明；定稿后的情况见第八节。）脚本在 `scripts/03_expression/`：

- `01_build_metacells.R`：读 RDS → 每个器官 × 细胞类型 × 重复内 k-means → counts 求和 → 基因过滤 → log1p(CP10k) → 写 loom 和表格。
- `02_validate_expression.py`（pySCENIC 0.12.1 容器）：用 loompy 打开 loom；检查基因 ⊂ 排序库、TF ⊂ 基因、无缺失值和负值；每个细胞只属于一个 metacell、总细胞数 115,395；56 个组都有 metacell；报告 metacell 大小分布、每组 metacell 数、保留基因数和 TF 数。
- `run_03_expression.slurm`：Normal 分区，4 CPU，96G，2 小时（只读检查 3 分钟就读完 RDS；旧版 5.5 分钟）。

计划输出（`03_expression/`）：

| 文件 | 内容 |
|---|---|
| `01_metacell_counts_raw.rds` | 原始求和 counts（全部 55,986 个基因 × metacell） |
| `02_metacell_metadata.tsv` | metacell ID、器官、细胞类型、重复、细胞数、总 UMI、检出基因数 |
| `03_cell_to_metacell.tsv` | 每个细胞 → metacell |
| `04_gene_filter.tsv` | 每个基因的检出比例、是否保留及原因 |
| `05_expression_for_scenic.loom` | log1p(CP10k)，保留基因 × metacell；行属性 `Gene`，列属性 `CellID` ← GRN、ctx、AUCell 用这个 |
| `06_grn_TF_list.txt` | GRN 的 TF 列表 |
| `07_partition_log.tsv` | 每个子组：细胞数、初始 k、合并小 metacell 次数、最终 metacell 数 |
| `summary.txt`、`sessionInfo.txt` | 统计与环境 |

## 七、下一步

你对 D1–D7 给出决定 → 我定稿脚本、把参数并进 config.yaml → 你同意后提交 03 → 看验证报告 → 再审查 04 GRN。

## 八、用户决定与定稿（2026-11-17 22:49 起，北京时间）

### 8.1 决定（全部按建议）

| 编号 | 决定 |
|---|---|
| D1 | 每个子组内在器官级 PCA 1:20 上做 k-means，seed 42，nstart 10；少于 10 个细胞的 metacell 并入最近的 metacell（按质心距离），不丢细胞；保存细胞 → metacell 对照表 |
| D2 | 子组 = 器官 × 细胞类型 × 重复（`sample` 列，如 `Root_Rep1`） |
| D3 | 目标 30 个细胞 / metacell，k = round(细胞数 / 30) |
| D4 | loom 用 log1p(CP10k)（总量用全部基因计算）；原始求和 counts 另存 `01_metacell_counts_raw.rds` |
| D5 | 保留基因：全局 ≥ 1% metacell 检出，或在任一器官 × 细胞类型组内 ≥ 50% metacell 检出（该组 ≥ 3 个 metacell）；且在排序库中 |
| D6 | GRN TF = 04 的 1,892 个候选 TF ∩ 保留基因 |
| D7 | 保留 unknown 细胞类型，元数据列 `is_unknown_cell_type` 标记 |
| 其他 | 全部 metacell 合在一起跑一个 GRN；根偏向的敏感性分析以后做 |

### 8.2 改了什么

- `scripts/config.yaml`：先备份为 `scripts/config.yaml.bak_before_03`。新增 `inputs.grn_tf_candidates`、`inputs.motif_supported_tfs`、`outputs.expression`（`03_expression/01_metacells`）、`outputs.expression_validation`（`03_expression/02_validation`）、`parameters.expression`（全部参数，含 `subset: null`、`expected_cells: 115395`、`expected_groups: 56`）。其余内容没动。
- `scripts/03_expression/`（定稿；草稿和 `config_03_expression_draft.yaml` 移到 `_archive/03_scripts_draft/`）：
  - `01_build_metacells.R`：所有参数从 config 读取；运行前检查输入和输出目录（存在就停止）；`subset` 只用于测试，并禁止测试子集写入正式的 `03_expression/`；新增 `07_partition_log.tsv`，元数据新增 `is_unknown_cell_type`、`UMI_in_kept_genes`。
  - `02_validate_expression.py`：检查 loom 能被 loompy 和 pySCENIC 自己的 `load_exp_matrix` 读入、行属性 `Gene` / 列属性 `CellID`；没有 NaN / Inf / 负值；基因 ⊂ 排序库；TF 列表 = 候选 TF ∩ loom 基因（并报告与 1,892 / 804 的重合）；每个细胞恰好分配一次、总数 = 115,395；没有 metacell 跨器官 / 细胞类型 / 重复；56 个组都有 metacell；metacell 大小分布；小于 10 的 metacell 只允许出现在整个子组都不足 10 时；按阈值复算基因过滤；把 log1p(CP10k) 还原成 counts 必须是整数、列合计 = `UMI_in_kept_genes`。
  - `run_03_expression.slurm`：Normal 分区、4 CPU、96G、2 小时；01 → 02 依次运行，任何一步失败作业就失败。

### 8.3 小样本测试（作业 77514，Fast，2 分 59 秒；输出在 `_scratch/03_test/`，没有写 `03_expression/`）

测试 config：`_scratch/03_test/config_test.yaml`，参数与正式相同，只处理 Tiller_Bud 的 Bud_axis（最小的组，171 个细胞）。

- 读 RDS 1.5 分钟；R 峰值内存约 13 GB（R 的 gc 统计；sacct 没记到 MaxRSS）。
- Rep1 91 个细胞：k = 3，其中 1 个少于 10 个细胞，并入最近的 → 2 个 metacell（55、36）；Rep2 80 个细胞：k = 3 → 3 个（53、14、13）。共 5 个，全部 171 个细胞都分配。
- 基因 55,986 → 保留 20,875（只有一个组，所以都是全局规则）；GRN TF 1,127 个（其中有 motif 594 个）。全量时基因数会不同，以正式结果为准。
- 验证**通过**：loompy 与 pySCENIC `load_exp_matrix` 读入一致（5 × 20,875）；基因全部在排序库；跨组 metacell 0；重复分配 0；还原 counts 的整数误差最大 9.1e-12。
- 说明：k-means 的 metacell 大小不完全均匀（这里 13–55），这是预期的；不同大小带来的深度差由 CP10k 消除。SCopeLoomR 提示“不是原始 counts，没加 nUMI”和“没有默认 embedding”，都不影响 pySCENIC。
- 修正：测试后把 `04_gene_filter.tsv` 中完全没有检出的基因的 `best_group` 改为空（原来会写一个组名，纯属显示问题）；slurm 内存从 160G 调为 96G。

### 8.4 正式运行命令（已于 23:14 提交，作业 77517）

```bash
cd /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep
sbatch scripts/03_expression/run_03_expression.slurm
```

预计 10–30 分钟（读 RDS 约 2 分钟；112 个子组的 k-means、求和、过滤几分钟；写约 2–3 万基因 × 约 3,850 个 metacell 的 loom 和验证几分钟）。日志：`logs/03_expression_<作业号>.out/.err`；结果看 `03_expression/01_metacells/summary.txt` 和 `03_expression/02_validation/validation_report.txt`。

## 九、正式运行结果（作业 77517，2026-11-17，北京时间）

### 9.1 作业

- 用户说“提交”后执行 `sbatch scripts/03_expression/run_03_expression.slurm`，Normal 分区，立即在 comput8 上开始。
- **COMPLETED，ExitCode 0:0**；23:14:51 开始，23:19:22 结束，**用时 4 分 31 秒**（01 建 metacell 3.2 分钟，其中读 RDS 1.5 分钟；02 验证约 1 分钟）。
- 内存：sacct 没记到 MaxRSS（这个集群对 R 子进程一直记不到）；R 的 gc 统计峰值约 14.6 GB，申请 96G 绰绰有余。
- `.err` 只有 SCopeLoomR 的两条提示：“矩阵不是原始 counts，没加 nUMI”（预期，loom 里是 log1p(CP10k)）和“没有默认 embedding”（只影响 SCope 可视化），都不影响 pySCENIC。

### 9.2 输出（`03_expression/01_metacells/`）

| 文件 | 大小 |
|---|---:|
| `01_metacell_counts_raw.rds` | 142 MB |
| `02_metacell_metadata.tsv` | 330 KB |
| `03_cell_to_metacell.tsv` | 11 MB |
| `04_gene_filter.tsv` | 4.6 MB |
| `05_expression_for_scenic.loom` | 232 MB（27,979 基因 × 3,520 metacell，float64） |
| `06_grn_TF_list.txt` | 1,525 个 TF |
| `07_partition_log.tsv` | 112 个子组 |

### 9.3 验证（`03_expression/02_validation/validation_report.txt`）：通过

- loompy 与 pySCENIC `load_exp_matrix` 读入一致（3,520 × 27,979）；行属性 `Gene`，列属性 `CellID`（另有 SCopeLoomR 自动加的 `nGene`）。
- 27,979/27,979 个基因在排序库中；没有 NaN / Inf / 负值。
- 115,395 个细胞全部分配，重复分配 0；跨器官 / 细胞类型 / 重复的 metacell 0。
- 56 个器官 × 细胞类型组、112 个子组都有 metacell；没有小于 10 个细胞的 metacell。
- 按阈值复算的基因过滤一致；log1p(CP10k) 还原成 counts 的最大误差 5.1e-11。

### 9.4 评估

1. **metacell 数 3,520**（预计约 3,850）。少了约 330 个，原因是 k-means 后合并了 329 个不足 10 个细胞的 metacell（`07_partition_log.tsv` 的 small_merged）。比旧版（2,714 个）多 30%。
2. **大小分布**：最小 10，四分位 20 / 30 / 42，平均 32.8，95% 分位 63，最大 140。
   - 10–14 个细胞 360 个，15–19 个 464 个，20–29 个 916 个，30–39 个 758 个，40–49 个 513 个，50–59 个 271 个，≥ 60 个 238 个（6.8%）。
   - k-means 本身大小不均，加上并入小 metacell，右尾较长。深度差由 CP10k 消除；大 metacell 只是更平滑，不影响正确性。以后如需更均匀，可以换成“平衡 k-means”，目前不必改。
3. **各组 metacell 数**（最少的几组）：Tiller_Bud Bud_axis 5（2 + 3），Leaf Parenchyma_cell 7，Flag_Leaf Fiber 7（2 + 5），Leaf Fiber 9，Tiller_Bud Shoot_apical_meristem 10，Spikelet Vascular_cylinder 10。最多：Leaf Mesophyll 273。这些小组在全局 GRN 中权重很小，它们的 regulon 主要来自大组的共表达，解释时要注意。
4. **器官占比**：Root 964（27.4%）、Culm 601、SP 521、SAM 424、Leaf 412、Tiller_Bud 280、Spikelet 184、Flag_Leaf 134。根偏向与预期一致（以后做敏感性分析）。重复不平衡也带进来了，例如 Root Epidermis Rep1 189 个、Rep2 58 个。
5. **深度**：每个 metacell 平均总 UMI，SAM 约 21 万，其他器官 6–10 万。CP10k 已经消除了总量差异，但 SAM 的 metacell 检出的基因更多、更不稀疏，这一点标准化消除不了。GRN 中 SAM 的低表达基因信号会相对更可靠。
6. **基因**：55,986 → **27,979**（全局规则 27,901，只靠组内规则另加 78，例如 Tiller_Bud Bud_axis、Flag_Leaf Vascular_cylinder 的特异基因）。旧版 34,438。保留基因占总 counts 中位 99.97%，最少 96.3%，过滤几乎没丢表达量。
7. **TF**：GRN 用 **1,525 个**（候选 1,892 中的 81%）；其中有 motif 的 **766 / 804**（旧版 793）。
   - 有 38 个有 motif 的 TF 因表达太少被过滤（检出的 metacell 数 0–35，全局阈值 1% = 36 个 metacell）。例如 LOC-Os02g05640 只差 1 个 metacell（35 个）。
   - 这些 TF 不会有 regulon。这是 D5 规则的直接结果，不是错误；以后需要的话可以做敏感性分析：不管表达多少都保留有 motif 的 TF。
8. unknown 细胞类型：57 个 metacell（Spikelet Seed-unknown 33、SP SP-unknown 24），元数据已标记。

### 9.5 结论

03 完成，没有问题需要重跑。下一步 04 GRN 的输入：`03_expression/01_metacells/05_expression_for_scenic.loom` 和 `06_grn_TF_list.txt`（还没开始审查）。
