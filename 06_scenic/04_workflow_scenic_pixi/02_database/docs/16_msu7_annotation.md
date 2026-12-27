# 16 · 日本晴 MSU7 基因注释标准化

[模块首页](../README.md) · [处理脚本](../scripts/16_standardize.py) · [独立复检](../scripts/check_annotation.py) · [共用输入](../scripts/msu7_inputs.py)

本步用日本晴 IRGSP-1.0 的 MSU7 注释，建立基因、转录本和注释转录起始位点（TSS）之间的对应关系。**保留全部模型。** 转座元件（TE）相关模型和官方代表模型分别标记。TSS 来自注释转录本的 5′ 端，不能仅据此确定某一细胞中的实际起始位点。

## 准备输入

在 Linux x86_64 服务器上从含 `pixi.toml` 和 `pixi.lock` 的项目根目录运行。先按[仓库首页](../../README.md#从这里开始)完成 01–03，按[04 安装环境](../../00_environment/04_database.md#安装环境)安装 `database`。第 16 步只使用该环境的 Python 标准库和系统 GNU `mv`，不依赖外部建库工具或表达矩阵。

只需要以下三组原件。链接中的下载、离线导入和复检命令均使用 `base` 环境。已准备好的组请直接复检，无需重复下载。

| 来源 | 在 `01_reference/raw/` 下读取 | 用途 |
| --- | --- | --- |
| [08 · MSU7](../../01_reference/docs/08_reference.md#下载-msu7) | `msu7/osa1_r7.asm.fa.gz` 和 `msu7/osa1_r7.all_models.gff3.gz` | 序列名称与长度，基因、转录本的坐标和归属 |
| [11 · 全部模型](../../01_reference/docs/11_gene_protein_ids.md#下载-msu7-蛋白和功能注释) | `msu7_proteins/osa1_r7.all_models.functional_annotation.txt.gz` | 模型功能描述 |
| [15 · 官方模型](../../01_reference/docs/15_msu7_models_repeats.md#模型组) | `msu7_models/` 中的代表 cDNA、代表蛋白、TE 相关蛋白共三份 FASTA | 按完整转录本编号标记代表和 TE 模型 |

使用第 08 步未掩蔽组装。无需第 15 步的 `msu7_repeats/`、RAP 编号表或 DAP-seq 数据。若缺少原件先完成对应组，处理脚本不会联网补下载。

## 首次生成

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/16_standardize.py
```

看到 `PASS  16` 后查看 `02_database/gene_annotation/`。五份结果共约 23.90 MB。脚本先写入临时目录，五份文件写完再发布。目标路径已存在时停止，包括空目录和符号链接。需要同时保留第二版时，请按[版本管理说明](../../00_environment/07_management.md#在新目录维护)建立独立副本。

## 只读复检

已有结果时可单独执行，不会重新运行处理脚本或改写文件。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_annotation.py
```

复检从原始 GFF3 的 312,495 条 `exon` 记录核对每个转录本的最外侧边界与 5′ 端。同时核对长度表、表头、编号、模型归属、功能、代表模型、TE 标记、顺序和 BED 坐标。预期末尾显示以下信息。

```text
基因 55,986，转录本 66,338，代表模型 39,049，TE 模型 17,272。
PASS  16  59,772 个基因与起点组合已按外显子复核，五份结果一致。
```

若出现 `FAIL`，先检查报错中的文件或编号。结果目录只应含下面五份文件。复检只读取 FASTA 的名称和长度，不替代原件的序列检查。怀疑上游版本或序列有误时，请先复检 08、11 和 15 的对应组。

## 读取结果

下列路径均相对于 `02_database/gene_annotation/`。表格为制表符分隔文本，`.tsv` 有一行表头。行数只计数据行。注释以 [UGA Release 7 原件](https://rice.uga.edu/download_osa1r7.shtml)为准。

| 文件 | 行数 | 如何关联 |
| --- | ---: | --- |
| `genes.tsv` | 55,986 | 唯一键 `gene_id`。基因范围取 GFF3 的 `gene` 行，`annotation` 为解码后的 `Note` |
| `transcripts.tsv` | 66,338 | 唯一键 `transcript_id`。由 `mRNA` 的 `Parent` 关联基因，`annotation` 来自第 11 步 |
| `tss.tsv` | 59,772 | 唯一键 `tss_id`。按 `gene_id` 和 `tss_1based` 分组，`transcript_ids` 用英文逗号列出完整编号 |
| `tss.bed` | 59,772 | 无表头。与 `tss.tsv` 同序，第 4 列为 `tss_id` |
| `chrom.sizes` | 14 | 无表头。两列分别为序列名与长度，单位 bp。含 Chr1–Chr12、ChrUn、ChrSy |

### 坐标和排序

- TSV 的 `chrom` 是序列名，`strand` 是方向。[GFF3 规范](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md)采用从 1 开始、两端均包含的坐标。`start_1based` 始终为左端，`end_1based` 始终为右端。正链 TSS 取 mRNA 左端，负链取右端。
- 每个起点的 `tss_id` 由完整 `gene_id`、`__TSS_` 和十进制起点组成。同一基因同一位置只保留一行。不同基因即使同链同坐标也分开保留。
- [BED6 规范](https://genome.ucsc.edu/FAQ/FAQformat.html#format1)从 0 开始，右端不计入。若起点为 p，则六列依次为染色体、p−1、p、起点编号、占位分数 0、链方向。每行恰好 1 bp。
- 基因按 `chrom.sizes` 的顺序、起止坐标和基因编号排序。转录本按基因分组，组内按编号字典序排列。TSS 和 BED 按参考序列、位置、基因编号排序。

### 计数和模型标记

- `transcript_count` 和 `te_transcript_count` 分别统计当前基因或起点关联的全部转录本数和 TE 相关转录本数。`tss_count` 是基因内的不同起点数。
- `representative_transcript_id` 和 `representative_tss_1based` 来自第 15 步官方代表模型及其 mRNA 边界。16,937 个没有官方代表模型的基因仍保留，两列均记为 `.`。不要默认选择后缀 `.1`。
- `is_representative` 和 `is_te_related` 只标记该转录本是否列入对应官方清单。`has_representative` 标记该起点是否有代表转录本。1 表示是，0 表示否。同一基因座或起点可同时关联两类不同转录本。
- MSU7 的 185 个 ChrUn 和 ChrSy 基因座仍按官方编号记录。例如 `ChrSy.fgenesh.mRNA.1` 的父基因为 `ChrSy.fgenesh.gene.1`。按点号截断会造成错误对应。

## 真实数据示例

| 需要留意的情况 | 本版结果 |
| --- | --- |
| 正链有多个起点 | `LOC_Os01g04020` 有两个起点。官方代表是 `.2`，起点为 1,746,418 |
| 负链方向 | `LOC_Os01g01340.1` 的起点为 170,389，对应 BED 区间 `[170388, 170389)` |
| 两种模型共享起点 | `LOC_Os01g06050.1` 是代表模型，`.2` 是 TE 相关模型。两者同在 2,894,707，起点表只列一行 |
| 不同基因共享起点 | `LOC_Os01g47210` 与 `LOC_Os01g47230` 都在 Chr1 负链 26,988,662，起点表仍有两行 |
| 基因边界不同于转录本边界 | `LOC_Os01g43372` 的基因左端为 24,808,519，唯一 mRNA 的左端为 24,811,070，正链 TSS 取后者 |

本批有 6,457 个多转录本基因，其中 3,034 个具有多个不同的注释起点。共 36 个基因的边界与其转录本的最外侧边界不完全一致。59,772 个基因与起点组合对应 59,757 个不同的染色体、链和位置组合，14 个位置被同链的多个基因共用。

在项目根目录查看共享起点示例，可执行下面这条只读命令。

```bash
awk -F '\t' 'NR == 1 || $2 == "LOC_Os01g06050"' 02_database/gene_annotation/tss.tsv
```

本步止于基因注释标准化。没有选择每个基因的唯一启动子，没有删除 TE 模型，也没有运行 TF 映射或建库。
