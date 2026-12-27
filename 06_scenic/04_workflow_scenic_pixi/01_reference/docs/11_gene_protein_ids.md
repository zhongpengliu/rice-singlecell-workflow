# 11 · 水稻基因与蛋白编号对照资源

[模块总览](../README.md) · [下载脚本](../scripts/11_download.py) · [复检脚本](../scripts/check_ids.py) · [编号核对表](../tables/11_jaspar_ids.tsv) · [基础参考](08_reference.md)

本步为后续核对基因、转录本、蛋白和别名准备原件。**日本晴是主参考。** 全水稻别名、历史记录和其他物种的蛋白引用分开保存。脚本保留多对多关系，不替换编号，不筛选 TF，也不建库。

## 开始前

在 Linux x86_64 服务器的仓库根目录执行。先完成 [01–03](../../README.md#从这里开始)，确认 `base` 显示 `OK`。本步用到 Python 标准库、curl 和 GNU mv，无需增加 Pixi 依赖。

```bash
bash 00_environment/07_status.sh base
```

- 新项目按需选择下面一组。已有五组时，直接做[只读复检](#只读复检)。每次只执行一条命令，查看末行的 `PASS` 和输出目录后停止。
- 共 16 份原件，约 45.36 MB。每组单独写到 `01_reference/raw/组名/`。目标目录或同名文件已存在时停止，不合并、不覆盖。
- 先在临时目录下载并检查，通过后再保存整组。正常报错时清理本次临时文件。连接提前断开时，curl 会从头重试当前文件，最多重试两次。仍失败时只需重跑这一组，也可[离线导入](#离线导入)。本步不下载前面步骤的数据。
- Ensembl、MSU 和 UniSave 指定了版本。UniProt 当前条目和 Oryzabase 性状表会更新。以下数量是 2026-12-26 获取的原件实测值，版本或条数变化会触发相应检查。仅凭条数相同不能保证不同日期的内容相同，复现实验请保留这批原件。

## 下载 RAP 注释和 Ensembl 对照表

```bash
pixi run --locked --no-install -e base python -E -s -B 01_reference/scripts/11_download.py rap_ensembl
```

查看 `raw/rap_ensembl/` 下的两份文件。本文中的 `raw/` 均指 `01_reference/raw/`。

| 文件 | 内容 |
| --- | --- |
| [Oryza_sativa.IRGSP-1.0.63.gff3.gz](https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-63/gff3/oryza_sativa/Oryza_sativa.IRGSP-1.0.63.gff3.gz) | 日本晴 IRGSP-1.0，35,806 条 `gene` 记录，其中 35,695 条来源为 `RAP2022-09-01`，另有 EMBL 和 DDBJ 记录 |
| [Oryza_sativa.IRGSP-1.0.63.uniprot.tsv.gz](https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-63/tsv/oryza_sativa/Oryza_sativa.IRGSP-1.0.63.uniprot.tsv.gz) | 126,230 行，涉及 35,020 个不同的 `gene_stable_id`。同时保留转录本、蛋白、外部编号和来源数据库 |

[RAP-DB 下载页](https://rapdb.dna.naro.go.jp/download/irgsp1.html)在准备时无法正常取件。本版采用 [Ensembl Plants release 63 分发的 RAP 注释](https://jun2026-plants.ensembl.org/Oryza_sativa/Info/Annotation)，未取得 RAP-DB 独立功能注释表。第 08 步的 [RAP–MSU 历史表](08_reference.md#下载-rap-与-msu-对照表)单独保留。

读取交叉引用时同时查看 `xref` 和 `db_name`。其中 4,056 行的 `db_name` 为 `Uniprot_gn_trans_name`。请勿将总行数当成有效 UniProt 蛋白数。

## 下载 MSU7 蛋白和功能注释

```bash
pixi run --locked --no-install -e base python -E -s -B 01_reference/scripts/11_download.py msu7_proteins
```

查看 `raw/msu7_proteins/`。从 [UGA 水稻基因组注释项目](https://rice.uga.edu/download_osa1r7.shtml)取日本晴第 7 版全部模型，含转座元件相关模型。

| 文件 | 内容 |
| --- | --- |
| [osa1_r7.all_models.pep.fa.gz](https://rice.uga.edu/osa1r7_download/osa1_r7.all_models.pep.fa.gz) | 66,338 个蛋白模型的 FASTA，保留完整模型编号和序列 |
| [osa1_r7.all_models.functional_annotation.txt.gz](https://rice.uga.edu/osa1r7_download/osa1_r7.all_models.functional_annotation.txt.gz) | 66,338 行功能注释，`model` 与 FASTA 编号集合一致 |

若已完成[第 08 步 MSU7](08_reference.md#下载-msu7)，还会比对 GFF3 的全部 `mRNA` 编号。看到“完全一致”表示跨文件比对通过。若提示跳过，准备好该 GFF3 后可单独复检本组。请保留 `.1`、`.2` 等后缀，66,338 是模型数。

## 下载水稻基因别名和历史编号

```bash
pixi run --locked --no-install -e base python -E -s -B 01_reference/scripts/11_download.py oryzabase
```

查看 `raw/oryzabase/`。这组用于查找候选名称，不能仅凭别名判定品种或唯一基因。

| 文件 | 范围与读法 |
| --- | --- |
| [OryzabaseGeneListAll.tsv](https://shigen.nig.ac.jp/rice/oryzabase/download/gene) | 全水稻性状基因表，22,360 个不同的 `Trait Gene Id`，含标准符号、别名、RAP ID 和 MSU ID。5,613 条记录的 RAP 与 MSU 两列都为空 |
| [RiceID_IRGSP1.0.zip](https://shigen.nig.ac.jp/rice/oryzabase/download/riceId) | 内含 `rice_id_20140620174522.txt`，138,933 行历史对照，含 `rapLocus`、`rapId`、`tigrId` 和 `uniprotAccessionNo`。旧编号需另核当前状态 |

官网提供的性状表文件名可能带日期，例如 `OryzabaseGeneListAll_20261125010001.txt`。脚本将它原样保存为 `OryzabaseGeneListAll.tsv`。手工下载后请按这个名称准备一份副本再离线导入。

性状表有两个同名的 `Gene name synonym(s)` 列，也有引号内换行。使用支持引号的 TSV 读取器并按列位置区分，直接按文本行数统计会出错。

## 下载日本晴参考蛋白组编号

```bash
pixi run --locked --no-install -e base python -E -s -B 01_reference/scripts/11_download.py uniprot
```

查看 `raw/uniprot/` 下的 `UP000059680.json` 和 `UP000059680.tsv.gz`。[UniProt 参考蛋白组](https://www.uniprot.org/proteomes/UP000059680)的[原始元数据](https://rest.uniprot.org/proteomes/UP000059680.json)明确标注 `cv. Nipponbare`。本组按蛋白组编号限定，物种分类号 `39947` 本身只能定位到粳稻。

表中有 48,896 个不同的 UniProt 主编号，其中 4,184 个已人工审阅，44,712 个未人工审阅。表内保留基因名称、同义词、基因座编号、EnsemblPlants、GeneID 和 RefSeq 等字段。这里下载编号和注释，蛋白序列见 MSU7 组。

例如 `A0A0N7KJT8` 对应的 `Gene Names (ordered locus)` 同时列出 `LOC_Os04g55560` 和 `Os04g0649100`。本批只有 4,074 条记录的 `Gene Names` 含 `LOC_Os`，空缺不能直接判作基因缺失。

## 核对 JASPAR 引用的蛋白编号

```bash
pixi run --locked --no-install -e base python -E -s -B 01_reference/scripts/11_download.py jaspar_ids
```

查看 `raw/jaspar_ids/` 下的 8 份原件。脚本读取随仓库提供的[第 08 步矩阵清单](../tables/08_jaspar_core.tsv)与[第 11 步编号核对表](../tables/11_jaspar_ids.tsv)，无需重新下载矩阵。

- `JASPAR2026_UniProtKB.json` 保存 21 个不同编号的 UniProtKB 查询结果。22 个矩阵中有两个引用同一编号 `Q75HX9`。
- 6 份 `编号.v版本.txt` 是已删除条目的 [UniSave 历史记录](https://rest.uniprot.org/unisave/Q0DH66?format=txt&versions=22)。版本号见核对表。
- `AP003273.tsv` 保存 [ENA 的品种记录](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=AP003273&result=sequence&fields=accession,description,scientific_name,tax_id,cultivar&format=tsv)，用于追溯 `Q5N9C9` 的来源。

| 核对表中 `status` | 不同蛋白编号 | 矩阵数 | 证据和限制 |
| --- | ---: | ---: | --- |
| `reference` | 13 | 14 | 属于本批日本晴参考蛋白组 `UP000059680` |
| `deleted` | 6 | 6 | 当前 UniProtKB 已删除。5 条历史条目直接写明日本晴，另 1 条 `Q5N9C9` 可由历史条目中的 EMBL 序列 `AP003273` 追溯到日本晴。这些编号需保留历史状态 |
| `outside` | 2 | 2 | [MA0961.2](https://jaspar.elixir.no/matrix/MA0961.2/) 引用的 [Q94JL3](https://rest.uniprot.org/uniprotkb/Q94JL3.json) 属拟南芥，[MA2475.1](https://jaspar.elixir.no/matrix/MA2475.1/) 引用的 [Q9XH35](https://rest.uniprot.org/uniprotkb/Q9XH35.json) 属籼稻。不能直接用作日本晴蛋白对应关系 |

核对表中 `tax_id` 指蛋白条目的分类号，已删除条目取历史值。逗号分隔的矩阵和名称按位置对应，点号代表不适用。这里保留 JASPAR 引用原貌。编号归属不能证明每个实验的 DNA 品种，发现引用冲突也不能单凭这一点判定矩阵错误。实验来源见[第 08 步证据说明](08_rice_experiments.md)。

## 离线导入

如果官网维护、网络慢或动态数据已更新，可从保存的同批原件导入。先把所需的组目录放在服务器的 `$HOME/downloads/rice_ids/` 下。若持有本版原件压缩包，解开外层 ZIP 后应看到以下结构。组内的 `.gz` 和 `.zip` 保持原样。

```text
rice_ids/
├── rap_ensembl/     2 份，GFF3 和 UniProt 交叉引用
├── msu7_proteins/   2 份，蛋白 FASTA 和功能注释
├── oryzabase/       2 份，性状基因表和历史对照
├── uniprot/         2 份，参考蛋白组元数据和编号表
└── jaspar_ids/      8 份，查询结果、6 份历史记录和 ENA 表
```

以导入 `rap_ensembl` 为例，在仓库根目录运行下面一条命令。导入其他组时，同时替换组名和路径末尾的目录名。`--from-dir` 指向直接存放本组原件的目录。只复制清单内的文件，原件和在线下载执行相同检查。已完成的组请直接复检。

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 01_reference/scripts/11_download.py rap_ensembl --from-dir "$HOME/downloads/rice_ids/rap_ensembl"
```

## 只读复检

单独复检某组时，在 `check_ids.py` 后面加上组名。例如，复检 MSU7 蛋白和注释可执行下面一条命令。

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 01_reference/scripts/check_ids.py msu7_proteins
```

五组齐全后，可执行完整复检。除逐组检查外，还会核对 21 个 JASPAR 引用编号在两份 UniProt 原件中的归属。复检不联网，不生成新文件。

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 01_reference/scripts/check_ids.py
```

看到五行分组 `PASS` 和末行 `PASS  第 11 步五组编号原件复检完成。` 即结束。若尚无第 08 步 MSU7 GFF3，跨步骤核对仍会提示跳过。

出现 `FAIL` 时先检查报错中的组名、原件名、来源和版本。需要换版时，按[独立新目录维护方法](../../00_environment/07_management.md#在新目录维护)操作，保留原始数据和已有结果。原件不随 Git 仓库分发。公开分享前分别核对数据提供方的使用条款。
