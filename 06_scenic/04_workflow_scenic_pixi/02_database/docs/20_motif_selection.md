# 20 · 水稻 TF–motif 证据分级与筛选

[模块首页](../README.md) · [处理脚本](../scripts/20_select_motifs.py) · [输入与表头](../scripts/selection_inputs.py) · [独立复检](../scripts/check_motif_selection.py) · [PBM 样本清单](../tables/20_pbm_samples.tsv)

**先看 `selected_pairs.tsv`，再按 `motif_id` 找 `selected.meme` 中的矩阵。** 同一个矩阵可以对应多个 TF，它对每个 TF 的证据可能不同。查某个配对为什么落选，用 `pair_decisions.tsv`。查实验来源或未确定的编号，分别看 `experimental_sources.tsv` 和 `review.tsv`。

本步按 MSU7 基因优先保留有实验来源的配对。没有这类配对时，只为第 17 步 PlantTFDB 名单内的基因保留推断或转移关系。主集有 9,873 个配对，其中 9,818 个（99.44%）属于间接证据。需要只看实验来源时，在配对表中选择 A、B 两级。

## 准备输入

在 Linux x86_64 服务器上进入含 `pixi.toml` 和 `pixi.lock` 的项目根目录。使用 [database 环境](../../00_environment/04_database.md#安装环境)的 Python 标准库和系统 GNU `mv`。首次复现请按[第 19 步准备输入](19_motifs.md#准备输入)备齐第 08、11、15 步所需原件，分别完成第 16、17、19 步及其复检。可按[第 17 步说明](17_tf_ids.md#准备输入)离线导入相同版本的原件。

| 位置 | 读取内容 |
| --- | --- |
| `02_database/tf_mapping/` | 第 17 步的 `tf_id_map.tsv`、`tf_genes.tsv` 和 `planttfdb_tfs.txt`，用来核对 MSU7 编号及 1,862 个名单内基因 |
| `02_database/motifs/` | 第 19 步的 `motifs.meme`、`motif_map.tsv`、`tf_motif_evidence.tsv` 和 `tf_motif_pairs.tsv` |
| `01_reference/tables/` | 仓库提供的 [CORE 清单](../../01_reference/tables/08_jaspar_core.tsv)、[GSE207402 样本表](../../01_reference/tables/13_GSE207402_samples.tsv)和独立复检用的[水稻来源清单](../../01_reference/tables/08_rice_evidence.tsv) |
| `02_database/tables/` | 本版提供的 [20_pbm_samples.tsv](../tables/20_pbm_samples.tsv)，按构建体号追溯两种芯片设计的 GEO 样本 |

第 20 步运行时不联网。只读仓库中的样本清单，无需下载第 13 步的峰表。也无需第 18 步的启动子、其他 DAP-seq 信号或单细胞表达矩阵。

## 首次处理

仅在 `02_database/motif_selection/` 不存在时单独执行。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/20_select_motifs.py
```

脚本先在 `02_database/` 下的临时目录写齐五份结果，再用 GNU `mv -nT` 整体移入。目标已存在时停止，包括空目录、普通文件或符号链接。并发运行时不会覆盖先完成的结果。看到 `PASS  20` 后单独复检。重做请使用[独立的新副本](../../00_environment/07_management.md#在新目录维护)，保留旧结果。

## 独立复检

已有结果时直接运行这一条。复检只读文件，不调用处理脚本，也不会自动运行下一步。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_motif_selection.py
```

本版通过时会显示

```text
A 级 3 对，B 级 52 对，C 级补充 9,818 对。排除 696 对，另有 335 条待核实记录。
PASS  20  9,873 个配对，771 个 MSU7 基因，1,331 个标准矩阵。
```

复检另从第 08 步来源清单、第 13 步材料和第 17 步编号重建实验对应关系。用名单减去已有实验配对的基因，独立求出可补充范围。逐行检查四张表，再按第 19 步原文逐字节比较 MEME 文件。复检验证当前输入与结果的一致性，原件或编号有疑问时先复检第 17、19 步。本版固定了来源版本、样本对应和预期数量。换库时需要在新副本重新核对这些依据。

## 分级与筛选

分级单位是 `motif_id` 和 `gene_id` 组成的唯一配对。等级说明本项目能追溯到的结合实验及其 DNA 材料，不能用作结合强度、统计显著性或细胞内调控的证明。

| 等级 | `evidence_basis` 与依据 | 第 19 步配对 | 保留配对 | 保留基因 |
| --- | --- | ---: | ---: | ---: |
| A | `Nipponbare_DNA`，可追到日本晴基因组 DNA 的 DAP-seq | 3 | 3 | 3 |
| B | `PBM`，蛋白结合微阵列 51 对。`Arabidopsis_DNA`，水稻蛋白配拟南芥 DNA 1 对 | 52 | 52 | 25 |
| C | 只有 CIS-BP 推断、PlantTFDB 转移或两者兼有 | 10,514 | 9,818 | 743 |
| 合计 | 主集按配对去重 | 10,569 | 9,873 | 771 |

1. 同一配对有实验和间接来源时归入 A 或 B，全部来源类型留在决策表中。跨库重复收录不增加等级。不会因为另一个 TF 共用矩阵、同家族或同名，就转给它实验证据。
2. 对同一个 MSU7 基因，保留全部 A、B 配对（`experimental`）。有此类配对时，排除该基因的其他 C 级配对（`experiment_available`，21 个基因共 267 对）。这条判断先于名单判断。
3. 剩余 C 级按基因查名单。名单内保留（`planttfdb_fallback`），名单外排除（`outside_planttfdb`，26 个基因共 429 对）。保留的 C 级含 `inferred` 9,565 对、`transfer` 134 对、`inferred_and_transfer` 119 对。

本次覆盖 PlantTFDB 名单内 769 个基因。另有两个名单外基因因 B 级来源保留，分别为 `LOC_Os02g57820` 和 `LOC_Os07g04670`。这里不按家族、转座元件标签或每基因矩阵数量再筛选。

## 如何追溯实验

- A 级都来自 [GSE207402](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE207402) 的 OsBZIP42、OsBZIP69 和 OsBZIP77。三个实验使用日本晴 DNA，共用 HALO-GST 对照 `GSM6285577`。CIS-BP 与 JASPAR 记录合计六行，对应三个配对。日本晴限定的是 [DNA 材料](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6285574)，不据此推定蛋白供体品种。
- B 级 PBM 包括 [Weirauch 等](https://pubmed.ncbi.nlm.nih.gov/25215497/) 的 48 对、[OsRR22](https://link.springer.com/article/10.1186/s12870-016-0932-z) 的 1 对和 [TB1](https://jaspar.elixir.no/matrix/MA1430.2/) 的 2 对。PBM 测量蛋白对芯片探针的偏好。TB1 的两个不同矩阵可追到同一研究。
- B 级还有 [G1 实验](https://pmc.ncbi.nlm.nih.gov/articles/PMC10927535/) 的 `MA2501.1`。[GSM7507493](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7507493) 使用拟南芥 DNA 的扩增文库，因此单列 `Arabidopsis_DNA`。
- [PBM 样本清单](../tables/20_pbm_samples.tsv)取自 [GSE53348](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53348) 和 [GSE121420](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE121420) 的公开样本说明。按蛋白来源 `Oryza_sativa` 和样本标题中的构建体号匹配，分别有 25 和 1 个构建体。`reported_tf` 保留来源名称，`hk_gsm` 和 `me_gsm` 指两种芯片设计，共 52 个样本号。比如 `pTH8740` 对应 [HK](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3436039) 与 [ME](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3436040)。不按近似名称补填其他库的样本号。

本步只追溯已有矩阵的来源。第 09–14 步收集的其他 DAP-seq 数据不会自动提升等级。没有重新分析原始读段、芯片信号或从峰中发现新 motif。

## 读取结果

文件在 `02_database/motif_selection/`。四张 TSV 表均有表头，用制表符分隔，`.` 表示没有可填值，多值用 `|` 连接。下列记录数不含表头。

| 文件 | 数量 | 用法 |
| --- | ---: | --- |
| `selected_pairs.tsv` | 9,873 对 | 看 `motif_id`、`gene_id`、`grade`、`evidence_basis` 和 `is_planttfdb`（1 在名单内，0 在名单外） |
| `selected.meme` | 1,331 个矩阵 | 只保留主集出现过的矩阵，每个编号一次，沿用第 19 步的次序、方向和概率值 |
| `pair_decisions.tsv` | 10,569 对 | 在主集前五列基础上记录来源行数 `evidence_rows`、库名 `sources`、证据类型 `evidence_types`、去留 `decision` 与原因 `reason` |
| `experimental_sources.tsv` | 60 条来源 | 按配对追溯 A、B 级的 55 对、28 个基因。同一研究可能被多个库收录，行数不能当独立实验数 |
| `review.tsv` | 335 条来源 | 矩阵有效但未对应到唯一的参考基因，查看 `mapping_status` 与 `candidate_gene_ids` |

用 `source` 和 `source_row` 查第 19 步逐条证据，用 `source` 和 `record_id` 查第 17 步编号。`reported_reference` 照录原表，含数据库论文号或字面值 `NULL`。`study_id` 和 `dna_context` 指追溯后的研究与材料。`trace_basis` 标明按构建体、PlantTFDB 文献、JASPAR 本条或跨库引用追溯。`geo_samples` 只填能明确匹配的样本。

第 19 步的 14,986 条记录中，10,814 条能组成配对。另有 335 条进入待核实表，含 331 条推断和 4 条带实验标签的记录。后四条为 `M02603_3.10`（`OsI_08196`）、`MA0961.2`、`MA1030.2`、`MA2475.1`。即使有实验编号，也不强行分配基因。待核实记录与被排除的 696 个配对分开计数。其余 3,087 条空矩阵和 750 条没有 motif 的记录保留在第 19 步。

## 使用示例

只看有日本晴 DNA 来源的 3 对。

```bash
awk -F '\t' 'NR == 1 || $3 == "A"' 02_database/motif_selection/selected_pairs.tsv
```

查看全部 55 个有实验来源的配对。

```bash
awk -F '\t' 'NR == 1 || $3 == "A" || $3 == "B"' 02_database/motif_selection/selected_pairs.tsv
```

查看 TB1 的两条 B 级保留记录和一条 C 级排除记录。

```bash
awk -F '\t' 'NR == 1 || $2 == "LOC_Os03g49880"' 02_database/motif_selection/pair_decisions.tsv
```

同一个矩阵在 TB1 上是 B 级，另外两个基因仍为 C 级。主集里有 19 个矩阵同时用于实验与间接配对。

```bash
awk -F '\t' 'NR == 1 || $1 == "CISBP_M01402_3_10"' 02_database/motif_selection/selected_pairs.tsv
```

核对 OsBZIP42 的两条来源是否指向同一实验 `GSM6285574`。

```bash
awk -F '\t' 'NR == 1 || $2 == "LOC_Os05g41070"' 02_database/motif_selection/experimental_sources.tsv
```

查看当前待核实表中带实验标签的 4 条记录。

```bash
awk -F '\t' 'NR == 1 || $8 != "cisbp_inferred"' 02_database/motif_selection/review.tsv
```

核对名单外保留的两个基因。

```bash
awk -F '\t' 'NR == 1 || $5 == 0' 02_database/motif_selection/selected_pairs.tsv
```

统计补充的间接配对，预期返回 `9818`。

```bash
awk -F '\t' 'NR > 1 && $3 == "C" {n++} END {print n+0}' 02_database/motif_selection/selected_pairs.tsv
```

本步到此结束。保留第 19 步原始结果和第 20 步这五份结果，尚未扫描启动子或建立 cisTarget 排名库。
