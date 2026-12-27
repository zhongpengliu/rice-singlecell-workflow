# 18 · 日本晴 MSU7 近端启动子序列提取

[模块首页](../README.md) · [处理脚本](../scripts/18_extract_promoters.py) · [独立复检](../scripts/check_promoters.py) · [第 16 步起点说明](16_msu7_annotation.md)

以注释转录起始位点（TSS）为 0，按转录方向提取 **上游 2,000 bp、TSS 本身和下游 500 bp**。范围为 −2,000 至 +500，含两端。每个 MSU7 基因保留一条序列，完整窗口为 2,501 bp。负链已反向互补。

这里用固定窗口定义近端启动子。序列可包含 5′ UTR、基因体、重复序列或邻近基因的一部分。注释起点不能直接说明某个组织或细胞实际使用哪个启动子。

## 准备输入

在 Linux x86_64 服务器上进入含 `pixi.toml`、`pixi.lock` 的项目根目录。先按[第 16 步](16_msu7_annotation.md#准备输入)准备原件、完成标准化和复检。用 [database 环境](../../00_environment/04_database.md#安装环境)已有的 Python 和 Biopython，无需再装软件。提交单个任务时运行对应的一条命令。

| 来自 | 所需文件及用途 |
| --- | --- |
| [08 · msu7](../../01_reference/docs/08_reference.md#下载-msu7) | 处理和复检均读 `01_reference/raw/msu7/osa1_r7.asm.fa.gz` 未掩蔽组装。复检还读 `osa1_r7.all_models.gff3.gz` |
| [11 · msu7_proteins](../../01_reference/docs/11_gene_protein_ids.md#下载-msu7-蛋白和功能注释) | 复检复用[原件读取函数](../scripts/msu7_inputs.py)，核对全部模型功能注释与 mRNA 编号 |
| [15 · msu7_models](../../01_reference/docs/15_msu7_models_repeats.md) | 复检用官方代表 cDNA、代表蛋白和 TE 相关蛋白的完整模型号 |
| [16 · gene_annotation](16_msu7_annotation.md#读取结果) | 处理读 `02_database/gene_annotation/` 中的 `genes.tsv`、`tss.tsv`、`chrom.sizes` |

第 17 步的名单用于标识潜在调控因子。第 18 步提供所有基因的候选调控序列，因此无需用 TF 名单过滤。保留 Chr1–Chr12、ChrUn、ChrSy 和 TE 相关模型。无需 DAP-seq、motif、重复掩蔽组装或表达矩阵。

## 首次提取

确认还没有 `02_database/promoters/`，再运行下面的命令。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/18_extract_promoters.py
```

看到 `PASS  18` 后查看 `02_database/promoters/`。三份结果共约 153.25 MB。脚本按染色体处理，不在原件目录解压或建索引。三份文件在临时目录写齐后通过 GNU `mv` 一起移入目标位置。目标路径已存在时停止，空目录和符号链接也不会覆盖。要改窗口或保留另一套规则，请在[独立新版本](../../00_environment/07_management.md#在新目录维护)中同步修改处理、复检和预期统计。

## 独立复检

已有结果时只运行下列命令。脚本不联网、不写文件，也不调用处理脚本。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_promoters.py
```

复检从原始 GFF3 的 mRNA 边界和官方模型名单重建每个基因的起点。处理脚本先切区间，负链再反向互补。复检脚本用 Biopython 先生成反向互补染色体，再按转录方向截取，逐条验证 FASTA 每个碱基、编号、行宽、BED6 和 TSV 所有字段。

本版预期输出如下。

```text
官方代表 39,049，无代表且单一起点 16,846，无代表且多起点 91。
PASS  18  55,986 条序列，140,018,607 bp，边界截短 3 条，含 N 的序列 163 条。
```

若出现 `FAIL`，优先查看报错中的基因号、文件名及方向。复检以当前原件为准，使用固定窗口和本批统计。它不检查第 16 步中间表在提取后有无变动。若怀疑中间表有误，另运行[第 16 步复检](16_msu7_annotation.md#只读复检)。

## 选择起点

第 16 步保留了 59,772 个基因与 TSS 组合。第 18 步为每个基因选一个有 mRNA 注释支持的起点，其他起点仍在第 16 步原表里。两个基因即使共用同一坐标也分别保留。

| `tss_source` | 基因数 | 选择规则 |
| --- | ---: | --- |
| `representative` | 39,049 | 优先用[UGA MSU7 官方代表模型](https://rice.uga.edu/download_osa1r7.shtml)的 mRNA 5′ 端。代表模型按最长 CDS 定义，不能据此推断表达量 |
| `single_tss` | 16,846 | 无官方代表，所有转录本只有一个不同的起点 |
| `five_prime` | 91 | 无官方代表且有多个起点。采用转录方向最靠 5′ 的已注释起点，正链取最小坐标，负链取最大坐标 |

最后一项是本项目的补充规则。不会默认取 `.1`、直接拿基因边界替代 TSS，或按 TE 标记剔除转录本。应用规则后有 1,162 个基因的所选起点不同于基因区间的 5′ 边界。替代起点的生物学意义需结合实验判断。

## 坐标与序列方向

设 TSS 在参考基因组中从 1 开始的坐标为 p，染色体长度为 L。窗口先在基因组上定位，再统一按转录方向输出。左端若小于 1 则取 1，右端若超过 L 则取 L。不补 N，不用另一侧的碱基凑足长度，不在相邻基因边界处截断。

| 链 | 未截短的基因组闭区间，含两端 | [BED6](https://genome.ucsc.edu/FAQ/FAQformat.html#format1) 左闭右开 | FASTA |
| --- | --- | --- | --- |
| 正链 | [p − 2,000, p + 500] | [p − 2,001, p + 500) | 参考正向序列 |
| 负链 | [p − 500, p + 2,000] | [p − 501, p + 2,000) | [反向互补序列](https://bedtools.readthedocs.io/en/latest/content/tools/getfasta.html) |

这两列区间采用不同的坐标起点。用 TSV 转 BED 时，只把基因组左端减 1，右端不变。序列内的 TSS 位置为实际的 `upstream_bp + 1`。完整序列的第 2,001 个碱基对应 TSS，负链也遵守这一规则。

## 读取结果

文件位于 `02_database/promoters/`。三份文件按第 16 步 `chrom.sizes` 顺序排列，同一参考序列内按窗口左端、右端和基因编号排序。第 n 个 FASTA 记录对应第 n 行 BED 和去掉表头后的第 n 行 TSV。

| 文件 | 数量 | 读法 |
| --- | ---: | --- |
| `promoters.fa` | 55,986 条序列 | 标题仅含原始 `gene_id`，保留 `LOC_Os` 下划线及 ChrUn、ChrSy 的完整名称。大写，每行最多 80 个碱基 |
| `promoters.bed` | 55,986 行 | 无表头，六列依次为染色体、左端、右端、基因号、占位分数 0、链方向 |
| `promoters.tsv` | 55,986 个基因 | 带一行表头。记录起点、选择依据、区间、实际长度及 N 数量 |

### TSV 字段

| 列 | 字段 | 含义 |
| --- | --- | --- |
| 1–5 | `gene_id`、`chrom`、`start_1based`、`end_1based`、`strand` | MSU7 基因、染色体、截短后窗口的左右端及转录方向。起止坐标从 1 开始，含两端 |
| 6–9 | `tss_1based`、`tss_id`、`tss_source`、`tss_count` | 基因组 TSS 坐标、第 16 步的起点编号、本步选择规则及该基因不同 TSS 总数 |
| 10–12 | `representative_transcript_id`、`tss_transcript_ids`、`tss_te_transcript_count` | 官方代表编号（无则为 `.`）、所选起点的全部转录本编号（逗号分隔）、其中 TE 相关模型数 |
| 13–15 | `upstream_bp`、`downstream_bp`、`tss_in_fasta_1based` | 按转录方向计算的两侧实际长度及 TSS 在 FASTA 中的位置 |
| 16–17 | `length_bp`、`n_count` | 序列长度和参考组装原有的未知碱基 N 数量 |

本批 28,082 个正链基因、27,904 个负链基因，合计 140,018,607 bp。55,983 条取满 2,501 bp，另外 3 条在参考序列右端截短，全部属于负链，损失发生在转录方向上游。163 条序列含 N，按每条记录累计 51,954 个 N，含重叠窗口的重复计数。没有全 N 序列。

| 截短基因 | 染色体 | 上游 bp | 下游 bp | TSS 在 FASTA 中的位置 | 总长度 bp | N 数量 |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `LOC_Os05g52120` | Chr5 | 1,143 | 500 | 1,144 | 1,644 | 1,000 |
| `LOC_Os09g40085` | Chr9 | 1,235 | 500 | 1,236 | 1,736 | 1,000 |
| `LOC_Os10g43075` | Chr10 | 1,243 | 500 | 1,244 | 1,744 | 1,000 |

### 使用示例

在仓库根目录执行，每次任选一条。下面的命令只打印结果。

查看一正一负两个例子。正链 `LOC_Os01g04020` 用 `.2` 代表模型，起点 1,746,418。负链 `LOC_Os01g01340` 起点 170,389，基因组区间 169,889–172,389。

```bash
awk -F '\t' 'NR == 1 || $1 == "LOC_Os01g04020" || $1 == "LOC_Os01g01340"' 02_database/promoters/promoters.tsv
```

查看上表中的三个边界截短基因。

```bash
awk -F '\t' 'NR == 1 || $16 < 2501' 02_database/promoters/promoters.tsv
```

统计没有官方代表且存在多个起点的基因。预期为 91。

```bash
awk -F '\t' '$8 == "five_prime" {n++} END {print n+0}' 02_database/promoters/promoters.tsv
```

查看 N 超过序列实际长度一半的记录。预期有 4 条，包括上表 3 条截短窗口，以及 `LOC_Os06g38603`（2,501 bp 中有 1,574 个 N）。这 4 条可用于扫描的已知序列较短，解读后续结果时请单独留意。

```bash
awk -F '\t' 'NR == 1 || 2*$17 > $16' 02_database/promoters/promoters.tsv
```

本步不删除含 N 的窗口，不合并重叠区间，不挑选组织特异性启动子。若在基因组浏览器查看坐标，请使用 BED。FASTA 的负链已按转录方向排列，勿二次反向互补。完成复检后在本步停止。
