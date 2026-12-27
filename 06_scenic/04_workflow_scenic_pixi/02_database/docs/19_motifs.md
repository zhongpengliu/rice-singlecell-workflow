# 19 · 水稻 TF motif 整理与标准化

[模块首页](../README.md) · [处理脚本](../scripts/19_standardize_motifs.py) · [三库输入](../scripts/motif_inputs.py) · [独立复检](../scripts/check_motifs.py)

每个 motif 描述 TF 在各个位置对 A、C、G、T 的相对偏好。这里统一三库的数值和方向，保留全部来源证据，包括推断、跨物种转移、空文件和未对应的 TF。需要矩阵时看 `motifs.meme`，查基因时先看 `tf_motif_pairs.tsv`，再用 `tf_motif_evidence.tsv` 追溯具体来源。

## 准备输入

在 Linux x86_64 服务器上进入含 `pixi.toml` 和 `pixi.lock` 的项目根目录。按[第 17 步准备输入](17_tf_ids.md#准备输入)完成第 16、17 步及其复检。第 19 步用 [database 环境](../../00_environment/04_database.md#安装环境)的 Python 标准库和系统 GNU `mv`，无需安装新软件。

| 位置 | 读取内容 |
| --- | --- |
| `01_reference/raw/cisbp/` | [CIS-BP 3.10](../../01_reference/docs/08_reference.md#下载-cis-bp) 水稻物种 ZIP、plus 表和 `pwms_all_motifs/` |
| `01_reference/raw/planttfdb/` | [PlantTFDB v5 Osj](../../01_reference/docs/08_reference.md#下载-planttfdb) 的 MEME 压缩文件和对应的信息表 |
| `01_reference/raw/jaspar/` | [JASPAR 2026 CORE 水稻](../../01_reference/docs/08_reference.md#下载-jaspar)的 22 份 JSON，版本按[仓库清单](../../01_reference/tables/08_jaspar_core.tsv)固定 |
| `02_database/tf_mapping/` | 第 17 步的 `tf_id_map.tsv` 和 `tf_genes.tsv`。使用 `source` 与 `record_id` 联合查找 |

另一台服务器可以按第 17 步说明离线导入同版原件，再分别运行前置步骤。第 19 步与第 18 步没有输入依赖。无需启动子序列、表达矩阵、DAP-seq 峰表或信号文件。

## 首次处理

仅当 `02_database/motifs/` 尚不存在时运行。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/19_standardize_motifs.py
```

看到 `PASS  19` 后，查看 `02_database/motifs/` 的四份结果。脚本在临时目录写齐后一次移入目标位置。已有同名文件、目录或符号链接时停止。需要更改阈值、版本或输入时，请先[创建独立副本](../../00_environment/07_management.md#在新目录维护)。

## 独立复检

已经生成结果时，只需运行这一条。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_motifs.py
```

复检只读原件和结果，不调用处理脚本。它直接从 CIS-BP 原包、Osj MEME 和 JASPAR JSON 读取数值，用精确分数重算概率和双向分组。从第 17 步基因汇总表反查编号，再核对明细、去重配对和每条 MEME 记录。两个脚本共用路径、列名和报错约定。

```text
1,578 个数值矩阵，85 个同向重复，72 个反向互补重复，另有 236 个空矩阵。
PASS  19  1,421 个标准 motif，14,986 条来源记录，10,569 个不同配对，797 个 MSU7 基因。
```

若出现 `FAIL`，按提示检查原库版本、矩阵号或表中行号。原件来源与 TF 归属分别用[第 08 步复检](../../01_reference/docs/08_reference.md#只读复检)和[第 17 步复检](17_tf_ids.md#独立复检)核对。这里验证本批输入与输出是否一致，不能证明原始实验、物种归属或生物学推断正确。

## 读取结果

所有 TSV 均以制表符分列，行数不计表头。`.` 表示缺失或不适用。多种来源和证据用 `|` 分隔。原库中已有的 `NULL` 等标记原样保留。

| 文件 | 本批数量 | 读取方法 |
| --- | ---: | --- |
| `motifs.meme` | 1,421 个 motif | 每组一个代表矩阵，宽 5–30 bp，合计 17,604 个位点 |
| `motif_map.tsv` | 1,814 行 | 每个来源矩阵号一行，包括 236 个仅有表头的文件。用 `source` 和 `matrix_id` 查标准 `motif_id` |
| `tf_motif_evidence.tsv` | 14,986 行 | 每条原始来源记录一行，保留无矩阵、转移、推断和未定编号 |
| `tf_motif_pairs.tsv` | 10,569 行 | 每个 `motif_id` 与 `gene_id` 组合一行。仅要求有数值、基因已对应，不按证据强弱筛选 |

### 矩阵标准化与去重

1. CIS-BP 按 `Pos A C G T` 读取，先逐份核对 ZIP。PlantTFDB 按基因号和 `Matrix_id` 匹配 MEME 与信息表，同一矩阵号重复出现时核对数值。JASPAR 的[位置频数矩阵](https://jaspar.elixir.no/docs/)先按 A、C、G、T 转为每个位点一行。
2. 每个位置的四个值分别除以该行总和，得到位置概率矩阵（PPM）。总和必须为正。CIS-BP 的 `M02602_3.10` 有两处原始值略高于 1，沿用第 08 步的舍入容差并重新归一化。没有补造空矩阵、加伪计数、修剪位点或计算对数分数。
3. 沿用[第 08 步比较规则](../../01_reference/docs/08_rice_experiments.md#重复情况)，将归一化的每个数值按十进制四舍六入五成双保留 8 位小数。要求同宽且逐项相等，或先将位点倒序、同时交换 A 与 T、C 与 G 后逐项相等。相似但未达到此标准的矩阵分别保留。
4. 按库名、原始矩阵号升序选每组首份作为代表，保留其原方向。标准 ID 由库名与原始矩阵号组成，去掉库名中的短横线，版本号中的点改为下划线。这个顺序仅用于稳定命名。`motif_map.tsv` 仍保留原库和完整版本号。
5. 输出[标准 MEME 文本](https://meme-suite.org/meme/doc/meme-format.html)，正负链均允许。代表矩阵从原值归一化后保留 14 位小数，将行和与 1 的舍入差加到概率最大的碱基上，并列时按 A、C、G、T 取首个。检查所有正值均保留且按 8 位小数重新判重的结果一致。未写入统一的 `nsites`、背景频率或 E 值，读取软件可能采用默认值。这些默认值不能当作实验观测数。

`motif_map.tsv` 的 `width` 为位点数。`relation` 取 `representative`（代表）、`same`（同向一致）、`reverse_complement`（反向互补一致）或 `empty`（仅有表头）。方向只描述矩阵间的对应方式，与启动子所在染色体的正负链无关。`group_gene_count` 为该标准组已有配对的不同基因数，空矩阵填 `.`。

| 来源 | 有数值的不同矩阵号 | 仅表头 | 同向重复 | 反向互补重复 | 作为代表 |
| --- | ---: | ---: | ---: | ---: | ---: |
| CIS-BP | 1,297 | 236 | 5 | 0 | 1,292 |
| PlantTFDB | 259 | 0 | 78 | 69 | 112 |
| JASPAR | 22 | 0 | 2 | 3 | 17 |
| 合计 | 1,578 | 236 | 85 | 72 | 1,421 |

PlantTFDB 的 269 条关系中，10 个矩阵号各对应两个基因。157 份重复矩阵中有 5 份是 CIS-BP 库内重复，147 份是 PlantTFDB 与 CIS-BP 共享，5 份是 JASPAR 与 CIS-BP 共享。所有原始关系都在明细中保留。

### 逐条追溯证据

`tf_motif_evidence.tsv` 的 `source_row` 从 1 开始，不计表头，分别指向 CIS-BP plus 表、PlantTFDB 信息表或 JASPAR 的 `08_jaspar_core.tsv` 清单。`source` 和 `record_id` 可与第 17 步联查。`source_tf_id`、`tf_name`、`family`、`matrix_id` 保留来源编号、名称、家族和原始矩阵号。

| `evidence_type` | 来源行数 | 可配对行数 | 标签依据 |
| --- | ---: | ---: | --- |
| `cisbp_direct` | 61 | 29 | 该行 `TF_Status=D`。其中 31 行为空矩阵，1 行有数值但 TF 未对应 |
| `cisbp_inferred` | 13,884 | 10,497 | 该行 `TF_Status=I`，保留推断关系 |
| `cisbp_none` | 750 | 0 | `TF_Status=N`，该行没有矩阵号 |
| `planttfdb_pbm` | 12 | 12 | 信息表标注 PBM 及 PMID 25215497 |
| `planttfdb_transfer` | 257 | 257 | `Datasource_ID` 明列 `transfer from`，保留来源 TF 和物种 |
| `jaspar_pbm` | 18 | 15 | CORE 条目给出的实验类型为 PBM |
| `jaspar_dap_seq` | 4 | 4 | CORE 条目给出的实验类型为 DAP-seq |
| 合计 | 14,986 | 10,814 | 同一配对可能来自多条记录 |

- CIS-BP 按 `TF_ID` 对应第 17 步。第 6 列 `DBID` 记录在 `source_tf_id`，第 14 列在 `origin_record`。`assay`、`origin`、`reference` 分别来自 `Motif_Type`、`MSource_Identifier` 和 `PMID`，引用可能指向数据库论文。一个 TF 同时含 D 和 I 时仍按每一行分别标注。
- PlantTFDB 信息表的 `Gene_id` 写入 `source_tf_id`，MEME 的 URL 中 `did` 转录本作为 `record_id`，要求第 17 步归属和家族一致。`assay`、`origin` 和 `origin_record` 分别保留 `Method`、`Datasource` 和 `Datasource_ID`，有明确 PMID 时写入 `reference`。转移记录的实验类型描述供体，不能用来证明水稻直接测定。
- JASPAR 以带版本的矩阵号作为 `record_id`，`source_tf_id` 为蛋白编号，`assay` 与 `reference` 取自 JSON 的 `type` 和 `source`。`origin` 为 CORE。`taxon` 保留原数据库的物种名或分类编号，不能据此确认品种。
- `gene_id` 和 `mapping_status` 沿用第 17 步。`relation_status` 依次判断无矩阵号（`no_motif`，750 行）、仅表头（`empty_matrix`，3,087 行）、有矩阵但 TF 未定（`unmapped_tf`，335 行），其余为 `linked`。缺失矩阵时仍保留已对应的基因号，缺失基因时仍保留有效矩阵号。

### 如何理解配对表

`tf_motif_pairs.tsv` 中的 `evidence_rows` 为明细行数，`sources` 和 `evidence_types` 分别汇总来源与证据标签，不按位置配对。`is_planttfdb` 表示是否在第 17 步 PlantTFDB 的 1,862 个基因名单中。797 个有配对的基因里，769 个在名单内，28 个在名单外。没有匹配的 TF 不等于不参与调控。

1,421 个标准 motif 中有 1,417 个已对应至少一个基因。其余 4 个来源编号为 `M07517_3.10`、`MA0961.2`、`MA1030.2`、`MA2475.1`，保留矩阵与未定原因，不凭相似名称指定基因。

**证据限制。** 10,569 个配对中，10,514 个只有推断或转移证据。其余 55 个至少带一条 CIS-BP 直接、PlantTFDB 论文或 JASPAR 来源标签，涉及 28 个不同基因。多个库可能重用同一实验。请查[实验来源说明](../../01_reference/docs/08_rice_experiments.md)，尤其是 `MA2501.1` 的水稻蛋白使用了拟南芥 DNA。不能把这 55 个配对都称作日本晴独立实验证据。

## 使用示例

从项目根目录任选一条执行。下面的命令只显示记录，不更改文件。

先用 `MA2422.1` 查标准编号，预期是 `CISBP_M00023_3_10`，方向为 `reverse_complement`。

```bash
awk -F '\t' 'NR == 1 || ($1 == "JASPAR" && $2 == "MA2422.1")' 02_database/motifs/motif_map.tsv
```

查看该矩阵的来源。OsbZIP42 在 CIS-BP 和 JASPAR 各有一条记录，追溯到同一实验来源 [GSE207402](../../01_reference/docs/13_GSE207402.md)。

```bash
awk -F '\t' 'NR == 1 || $14 == "CISBP_M00023_3_10"' 02_database/motifs/tf_motif_evidence.tsv
```

查看合并后的配对。两条来源对应 `LOC_Os05g41070`，只占一行。

```bash
awk -F '\t' 'NR == 1 || $1 == "CISBP_M00023_3_10"' 02_database/motifs/tf_motif_pairs.tsv
```

查看没有 MSU7 配对的 4 个标准矩阵。条件限定代表行，避免把同组别名重复计数。

```bash
awk -F '\t' 'NR == 1 || ($5 == "representative" && $6 == 0)' 02_database/motifs/motif_map.tsv
```

统计仅含推断或转移标签的配对。预期输出 `10514`。

```bash
awk -F '\t' 'NR > 1 && $5 !~ /cisbp_direct|planttfdb_pbm|jaspar_pbm|jaspar_dap_seq/ {n++} END {print n+0}' 02_database/motifs/tf_motif_pairs.tsv
```

查看同一个配对同时有 CIS-BP 直接和推断标签的情况。预期有 2 个配对。

```bash
awk -F '\t' 'NR == 1 || ($5 ~ /cisbp_direct/ && $5 ~ /cisbp_inferred/)' 02_database/motifs/tf_motif_pairs.tsv
```

完成复检后停在第 19 步。本步未筛选证据、从峰表发现新 motif、转换 Cluster-Buster 权重或扫描启动子。配对表保留供后续选择的来源标签，尚未生成 pySCENIC 注释文件或 cisTarget 排名库。
