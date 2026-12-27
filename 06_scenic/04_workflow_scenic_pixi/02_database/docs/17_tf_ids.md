# 17 · 水稻 TF 基因编号统一

[模块首页](../README.md) · [处理脚本](../scripts/17_tf_ids.py) · [独立复检](../scripts/check_tf_ids.py) · [输入与列名](../scripts/tf_inputs.py)

把 PlantTFDB、CIS-BP、JASPAR 和已整理的 DAP-seq 实验记录对应到第 16 步日本晴 MSU7 的 `gene_id`。保留原编号、候选和未定原因。这里的“统一”只涉及基因座，不能据此判断测定蛋白的品种、具体剪接体或 motif 质量。

**选文件时先看用途。** 查 PlantTFDB 的 TF 名单用 `planttfdb_tfs.txt`，每行一个基因。查其他来源补充了哪些基因用 `tf_genes.tsv`。追溯某个编号用 `tf_id_map.tsv` 和 `rap_evidence.tsv`。本步不分析峰，不处理矩阵或启动子。

## 准备输入

在 Linux x86_64 服务器上，进入含 `pixi.toml` 和 `pixi.lock` 的项目根目录。先装好 [base](../../00_environment/03_base.md) 和 [database](../../00_environment/04_database.md#安装环境)。本步只使用 Python 标准库和系统 GNU `mv`。无需 R、pySCENIC、建库工具或表达矩阵。

1. 按[第 16 步说明](16_msu7_annotation.md#准备输入)准备三组原件，完成注释标准化并复检。保留 `gene_annotation/genes.tsv` 和 `gene_annotation/transcripts.tsv`。
2. 按下表补齐其余编号资料。每次只选缺少的一组，已有原件直接复检。新服务器可按第 08、11 步的离线导入方法复用同批原件。不同日期下载的动态数据可能变化。
3. 保留仓库内的 `01_reference/tables/` 清单。第 17 步读取实验样本信息，无需另下峰表、bigWig 或 FASTQ。

| 步骤 | 在第 16 步基础上还需准备的组 | 用途 |
| --- | --- | --- |
| [08 基础参考](../../01_reference/docs/08_reference.md) | `planttfdb`、`cisbp`、`rap_msu`、`jaspar` | Osj TF 表、CIS-BP 3.10 元数据、RAP–MSU 历史对照和 JASPAR 2026 CORE 原件 |
| [11 编号资料](../../01_reference/docs/11_gene_protein_ids.md) | `rap_ensembl`、`oryzabase`、`uniprot`、`jaspar_ids` | IRGSP-1.0 的 RAP 注释和蛋白交叉引用、RiceID 及性状表、日本晴参考蛋白组、UniSave 历史条目 |

需要补齐八组时，按上表链接逐组下载，或导入旧项目保留的 `01_reference/raw/组名/`。处理和复检各自都不会下载或更新文件。

## 首次处理

只在还没有 `02_database/tf_mapping/` 时运行。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/17_tf_ids.py
```

看到 `PASS  17` 后查看 `02_database/tf_mapping/`。脚本先写临时目录，四份文件写齐后再一并移入目标位置。目标路径已存在时停止，包括空目录和符号链接。需要改规则或换版本时先[创建独立副本](../../00_environment/07_management.md#在新目录维护)。

## 独立复检

已有结果时只运行下面的命令。它不调用处理脚本、不联网、不写结果。它从 MSU7 原始 GFF3 核对区间和转录本归属，核对 22 份 JASPAR JSON 与 Ensembl 蛋白交叉引用，再逐行核对 RAP 候选、判定、来源记录、基因汇总及单列名单。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_tf_ids.py
```

本版原件的预期末两行如下。

```text
PlantTFDB 名单 1,862 个基因，各来源并集 2,072 个基因。
PASS  17  已复核 1,527 个 RAP 编号和 4,048 条来源记录，已对应 3,976，未定 72。
```

出现 `FAIL` 时先按提示核对文件、版本或编号。第 08、11、16 步各有单独复检。处理和复检共用输入解析，判定与汇总分开实现。复检针对这批原件和规则，不能保证识别所有同格式、同数量的上游变更，也不验证实验本身。

## 读取结果

以下文件位于 `02_database/tf_mapping/`。三份 TSV 都有一行表头，行数只计数据行。`.` 表示无值或不适用，多值用竖线 `|` 分隔。家族原文中的逗号保留。

| 文件 | 行数 | 一行表示什么 |
| --- | ---: | --- |
| `planttfdb_tfs.txt` | 1,862 | 一个 PlantTFDB Osj 基因，无表头，已去重并按编号排序 |
| `tf_genes.tsv` | 2,072 | 一个已对应的 MSU7 基因，含来源、家族、模型和 TE 信息 |
| `tf_id_map.tsv` | 4,048 | 一个来源记录，联合主键为 `source` 和 `record_id`，未定记录也保留 |
| `rap_evidence.tsv` | 1,527 | 本步涉及的一个 RAP 编号及各对照表中的原始候选 |

### 来源和计数

| 来源 | 原记录 | 已对应 | 不同基因 | 已在 PlantTFDB 名单 |
| --- | ---: | ---: | ---: | ---: |
| [PlantTFDB v5 Osj](https://planttfdb.gao-lab.org/index.php?sp=Osj) 转录本 | 2,408 | 2,408 | 1,862 | 1,862 |
| [CIS-BP 3.10](https://cisbp.ccbr.utoronto.ca/) TF 编号 | 1,537 | 1,468 | 1,458 | 1,249 |
| [JASPAR 2026 CORE](../../01_reference/tables/08_jaspar_core.tsv) 矩阵编号 | 22 | 19 | 17 | 16 |
| [GSE299004](../../01_reference/tables/09_GSE299004_samples.tsv) 实验样本 | 56 | 56 | 23 | 23 |
| [GSE266156](../../01_reference/tables/12_GSE266156_samples.tsv) 实验样本 | 2 | 2 | 1 | 1 |
| [GSE207402](../../01_reference/tables/13_GSE207402_samples.tsv) 实验样本 | 3 | 3 | 3 | 3 |
| [Cold 冷响应](../../01_reference/tables/14_rice_cold_regulome.tsv) 本研究基因 | 20 | 20 | 20 | 20 |

不同来源可以指向同一个基因。四组 DAP-seq 共涉及 47 个不同基因。对照和冷响应论文复用的 3 份旧数据不计入这些记录。GSE207402 经 JASPAR 清单关联，同一实验只能按同一来源理解。

**并集多出的 210 个基因要分开看。** 209 个来自 CIS-BP，其中 182 个仅有 `N` 标签，26 个仅有 `I`，1 个同时有 `D` 和 `I`。还有 1 个基因来自 JASPAR。未因 TE 或缺少代表转录本而剔除基因。PlantTFDB 名单内有 132 个基因的全部转录本均标记为 TE 相关。使用表达数据时还需核对物种、注释版本和表达矩阵行名。

### 基因汇总字段

`tf_genes.tsv` 以 `gene_id` 为主键。`is_planttfdb=1` 表示列入单列名单。`planttfdb_families`、`planttfdb_transcripts` 分别汇总家族和转录本，两列独立排序，不按位置配对。7 个基因有两种家族标注，具体对应关系查来源表。

`cisbp_tf_ids`、`jaspar_matrices` 和 `dap_sources` 分别列出 CIS-BP TF 编号、带版本的 JASPAR 矩阵和 DAP-seq 来源。`representative_transcript_id`、`te_transcript_count`、`transcript_count` 沿用[第 16 步](16_msu7_annotation.md#读取结果)，统计该基因全部模型。

### 来源表和判定规则

`tf_id_map.tsv` 的前 11 列记录来源，后 4 列给出判定。

| 列 | 读法 |
| --- | --- |
| `source`、`record_id` | 库名或实验来源，以及转录本、CIS-BP TF、JASPAR 矩阵、GSM 或 Cold 基因编号 |
| `source_tf_id`、`tf_name`、`family` | 来源使用的标识、名称或核对用符号、原家族。不同库的家族命名分别保留 |
| `cisbp_status` | 同一 TF 的原标签合集。D 为直接、I 为推断、N 为该库无 motif。一个 TF 可同时有 D 和 I，不能推断每条关系都属直接实验 |
| `jaspar_matrix`、`uniprot_id`、`protein_status` | 关联矩阵、蛋白主编号和归属。参考蛋白组为 `reference`，历史删除为 `deleted`，范围外为 `outside` |
| `rap_id`、`reported_msu_id` | 规范大小写后的 RAP 编号、来源表或参考蛋白条目明列的 MSU 基因编号 |
| `method`、`status` | 下表中的查找路径和判定结果。只有 `status=mapped` 可按 `gene_id` 连接 |
| `gene_id`、`candidate_gene_ids` | 最终 MSU7 基因号与所有候选。未定时 `gene_id` 为点号，候选中可能有当前版本缺失的历史编号 |

| `method` | 查找路径 |
| --- | --- |
| `msu_parent` | PlantTFDB、GSE299004 用完整转录本查第 16 步的 Parent。PlantTFDB 明列的 Gene_ID 也要一致 |
| `msu_gene` | 原始 MSU 基因号直接核对第 16 步基因表 |
| `rap` | CIS-BP 表有两个同名 DBID。第 6 列是 TF 编号，第 14 列为 motif 来源编号。只对严格符合 `OS01G0131600` 这种格式的编号规范大小写，再查 RAP 证据 |
| `protein_rap` / `protein_msu` | JASPAR 用蛋白主编号，CIS-BP 的 4 个条目用完整 Entry Name，精确查[日本晴参考蛋白组](https://www.uniprot.org/proteomes/UP000059680)的 ordered locus。蛋白条目明列 MSU 编号时，还须与唯一同链重叠的候选相符 |
| `unisave_rap` | [第 11 步核实的旧蛋白](../../01_reference/tables/11_jaspar_ids.tsv)按 UniSave 指定版本的 OrderedLocusNames 追溯，始终保留删除状态 |
| `symbol_checked` | [GSE266156](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE266156) 原样本只给出 OsWRKY11-Halo。按 Oryzabase 标识 6522 的精确别名、RAP 名称 WRKY11、MSU7 注释和坐标核对到 `LOC_Os01g43650`。这是基于多份注释的推断，GEO 未给出该基因号 |
| `jaspar_link` | [GSE207402](../../01_reference/docs/13_GSE207402.md) 按清单的版本化矩阵号和蛋白名称核对到 JASPAR，再追溯历史蛋白的 RAP 编号 |
| `none` | 无可用的确定路径。保留原编号，不做模糊名称匹配 |

### RAP 证据

[RAP-DB 和 MSU7 共用日本晴 IRGSP-1.0 参考序列](https://rapdb.dna.naro.go.jp/faq.html)。两套注释的基因边界和模型仍可能不同。`rap_evidence.tsv` 按以下规则生成。

1. `rap_id` 为本步涉及的 RAP 基因。`rap_msu_state` 区分第 08 步历史表有模型（listed）、有行但空白（blank）、无该行（absent）。`rap_msu_models` 与 `riceid_models` 保留 RAP–MSU 和 [RiceID](https://shigen.nig.ac.jp/rice/oryzabase/download/riceId) 的完整模型号。
2. `oryzabase_genes` 和 `uniprot_genes` 来自 [Oryzabase 性状表](https://shigen.nig.ac.jp/rice/oryzabase/download/gene)的 RAP ID、MSU ID 列和 UniProt 的 ordered locus 字段。只用一行中仅有一个明确 RAP 编号的记录，避免不同编号任意配对。
3. 现有模型按 Parent 合并到基因。历史模型只接受明确的 `LOC_Os` 数字段加转录本后缀，缺失模型保留其候选基因号。四处候选取并集写到 `candidate_gene_ids`，不按支持票数选择。多候选即保留歧义，即使其中仅剩一个在第 16 步基因表中也不自动指派。
4. `chrom`、`start_1based`、`end_1based`、`strand` 是 Ensembl Plants 63 中 RAP 基因的区间，1 起点、含两端。`overlapping_gene_ids` 是候选中同染色体、同链、至少重叠 1 bp 的基因。仅当候选唯一、MSU7 可查且满足该条件时，RAP 路径才给出 `status=mapped` 和 `gene_id`。不按邻近距离或坐标单独推断对应关系。

本批 1,462 个 RAP 编号通过。其中 50 个由补充对照表找回，第 08 步历史表中 29 个无行、21 个空白。RAP 表有 29 个多候选，来源表只有 28 条记录因多候选未定。差别来自 [G1 的参考蛋白 Q8GVZ6](https://www.uniprot.org/uniprotkb/Q8GVZ6/entry)。该蛋白明列 `LOC_Os07g04670`，与唯一同链重叠的候选一致，因此 [MA2501.1](https://jaspar.elixir.no/matrix/MA2501.1/) 走 `protein_msu`。RAP 编号 `Os07g0139300` 在证据表里仍保留两个候选。

## 查看未定记录

| `status` | 来源记录数 | 原因 |
| --- | ---: | --- |
| `multiple_msu` | 28 | 同一 RAP 编号有多个候选基因 |
| `no_link` | 27 | 已知 RAP 编号，四处对照未提供明确的 MSU 编号 |
| `missing_msu7` | 5 | 历史表唯一候选未出现在第 16 步基因表 |
| `missing_rap63` | 4 | 历史表有对应，当前采用的 RAP 注释无该基因，无法核实位置 |
| `interval_conflict` | 0 | 唯一候选与 RAP 区间的染色体、链或重叠条件不符 |
| `unrecognized_id` | 5 | CIS-BP 的其他标识，无法精确匹配本批参考蛋白组或基因号 |
| `outside_reference` | 2 | MA0961.2 引用拟南芥蛋白 Q94JL3，MA2475.1 引用籼稻蛋白 Q9XH35 |
| `no_locus` | 1 | MA1030.2 引用的 Q5N9C9 已删除，历史记录无明确 ordered locus |

合计 72 条，其中 CIS-BP 69 条、JASPAR 3 条。编号暂未确定不能推断基因不存在。查蛋白归属和历史依据见[第 11 步](../../01_reference/docs/11_gene_protein_ids.md#核对-jaspar-引用的蛋白编号)。

以下命令均在仓库根目录执行，只打印结果。查看 72 条未定记录时保留表头。

```bash
awk -F '\t' 'NR == 1 || $13 != "mapped"' 02_database/tf_mapping/tf_id_map.tsv
```

查看一个有两个候选的 RAP 编号。应同时看到 `LOC_Os05g03860`、`LOC_Os05g03865`，最后一列为空值标记 `.`。

```bash
awk -F '\t' 'NR == 1 || $1 == "Os05g0129300"' 02_database/tf_mapping/rap_evidence.tsv
```

查看一个基因的两个转录本和家族，分别为 `.1` 的 MYB 和 `.2` 的 MYB_related。

```bash
awk -F '\t' 'NR == 1 || ($1 == "PlantTFDB" && $14 == "LOC_Os01g74410")' 02_database/tf_mapping/tf_id_map.tsv
```

查看 210 个未列入 PlantTFDB 单列名单的候选基因。

```bash
awk -F '\t' 'NR == 1 || $2 == 0' 02_database/tf_mapping/tf_genes.tsv
```

完成复检后在此停止。是否纳入补充候选、如何处理 TE 和不同证据等级，留到相应步骤决定。
