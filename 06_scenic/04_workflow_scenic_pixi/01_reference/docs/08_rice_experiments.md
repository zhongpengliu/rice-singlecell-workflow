# 08 · 水稻 TF 结合实验来源

[模块总览](../README.md) · [返回第 08 步](08_reference.md) · [JASPAR 22 个矩阵](../tables/08_jaspar_core.tsv) · [原两库的 73 条来源记录](../tables/08_rice_evidence.tsv) · [日本晴 multiDAP-seq 样本索引](../tables/08_GSE299004_rice.tsv)

本页汇总矩阵的原始实验、重复收录和相关的公开峰表。08 只下载五组基础参考。按需选择 [09 日本晴实验](09_GSE299004.md)、[10 同板对照](10_GSE299004_controls.md)、[12 OsWRKY11](12_GSE266156.md)、[13 OsBZIP](13_GSE207402.md) 或 [14 日本晴冷响应](14_rice_cold_regulome.md) 获取对应原件。各步均不下载 FASTQ，不从峰推导 motif。

## 已收录的矩阵和来源

| 来源 | 本版数据中能查到什么 | 阅读时注意 |
| --- | --- | --- |
| [CIS-BP 3.10](https://cisbp.ccbr.utoronto.ca/bulk.php) | plus 表中 `TF_Status=D` 共 61 条。其中 30 条有数值，31 条 TRANSFAC 记录只有表头 | 30 条包含 25 条 Weirauch PBM、1 条 Lambert PBM 和 4 条转录自 JASPAR 的记录。Lambert 条目原表 PMID 为 `NULL`。数据库论文编号不能代替每项实验的原始出处 |
| [PlantTFDB v5 Osj](https://planttfdb.gao-lab.org/download.php) | 269 条关系中，12 条为标注 PMID 25215497 的 PBM，另外 257 条的 `Datasource_ID` 标有 `transfer from` | 不能仅凭物种列或 `Method` 列判断水稻直接证据 |
| [JASPAR 2026 CORE](https://jaspar.elixir.no/about/) | 22 个含数值的 PFM，18 个标为 PBM，4 个标为 DAP-seq | 按数据库的实验类型和来源编号记录。相同的研究、蛋白或矩阵可以被多个库收录，三行不能直接相加 |

[两库来源表](../tables/08_rice_evidence.tsv)逐行列出 61 条 D 记录和 12 条有论文编号的 PBM 记录。保留原 TF 标签和矩阵 ID，`numeric_matrix=no` 表示原件无矩阵数值。`source_record` 取自 CIS-BP 的 `DBID` 或 PlantTFDB 的 `Datasource_ID`。`pubmed_as_reported` 沿用原表，可能指向数据库论文。此表仅供追溯，不作为建库输入。原始下载中仍保留间接推断和转移记录。

### JASPAR 逐项追溯

[完整清单](../tables/08_jaspar_core.tsv)中 `source` 纯数字为 PubMed 编号，`GSE` 开头为 GEO 系列号。用带版本号的 `matrix_id` 查 [JASPAR](https://jaspar.elixir.no/) 或直接查看对应原始 JSON。

| 来源 | 条数 | TF 和实验 | 能确认的范围 |
| --- | ---: | --- | --- |
| [Weirauch 等，PMID 25215497](https://pubmed.ncbi.nlm.nih.gov/25215497/) | 16 | PBM，如 DREB1G、OsCCA1、HOX6 | 与前两库共享研究来源，不能把再次收录算作独立重复验证 |
| [PMID 27931185，图 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC5146874/) | 1 | [OsRR22](https://jaspar.elixir.no/matrix/MA1409.2/)，PBM | 论文报告了 OsRR22 的结合偏好。原研究未为 OsRR27 和 OsRR29 找到显著富集的 motif |
| [PMID 31133749](https://pubmed.ncbi.nlm.nih.gov/31133749/) | 1 | [TB1](https://jaspar.elixir.no/matrix/MA1430.2/)，JASPAR 标为 PBM | 论文包含模型预测。此处按数据库记录来源，未独立复核 TB1 的原始芯片测量 |
| [GSE207402](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE207402) | 3 | OsbZIP42、OsbZIP69、OsbZIP77，DAP-seq | [第 13 步](13_GSE207402.md)提供实验与对照峰表。三份矩阵在本版 CIS-BP 中均有对应项，来源相同 |
| [PMID 38412122](https://pmc.ncbi.nlm.nih.gov/articles/PMC10927535/) · [GSM7507493](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7507493) | 1 | [G1](https://jaspar.elixir.no/matrix/MA2501.1/)，ampDAP-seq，库中归入 DAP-seq | 蛋白来自水稻，DNA 来自拟南芥。支持蛋白结合偏好，不能把该样本的峰坐标当作日本晴基因组坐标 |

PBM 是蛋白结合微阵列。DAP-seq 是 DNA 亲和纯化测序。两种体外结果都不能单独证明某个水稻细胞内存在特定的 TF–靶基因调控关系。

### 重复情况

对比本版 1,297 个含数值的 CIS-BP 矩阵、259 个不同 PlantTFDB 矩阵 ID 和 22 个 JASPAR 矩阵。只为比较，将每个位点的 A/C/G/T 除以该位点总和，保留 8 位小数。等宽且逐项一致或反向互补后逐项一致视为数值相同。没有进行相似度聚类或删改原件。

| JASPAR | TF | 对应 CIS-BP |
| --- | --- | --- |
| MA1409.2 | OsRR22 | M01018_3.10 |
| MA2401.1 | Os05g0437700 | M01915_3.10 |
| MA2422.1 | OsbZIP42 | M00023_3.10 |
| MA2423.1 | OsbZIP69 | M00024_3.10 |
| MA2424.1 | OsbZIP77 | M00025_3.10 |

其余 **17 个**在该精度下没有完全匹配，尚不能据此认定新增 17 个 TF。例子有两个。MA1033.1 和 MA2401.1 使用同一 UniProt 编号 Q75HX9。MA0961.2 和 MA2350.1 保留 8 位时有差别，取 3 位时一致。清单中的 `cisbp_equal` 记录这次比对，点号表示未找到上述相同矩阵。下载复检不会重新做跨库去重。

## 水稻直接实验与补充来源

优先检查 [GSE299004](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE299004) 的水稻子集。[原始研究](https://www.nature.com/articles/s41477-025-02047-0)用多种植物的 TF 测试不同物种的基因组 DNA，不能只看 GEO 的物种栏。

- 在[本系列的公开样本记录](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE299004&targ=gsm&form=text&view=brief)中核对 `genotype`、`tf source_species` 和 `tf id`。362 条记录中，56 条的 TF 来源为 `Oryza_sativa_Nipponbare`，282 条为其他物种 TF，24 条为阴性对照。
- [日本晴样本索引](../tables/08_GSE299004_rice.tsv)按原始 `tf id` 列出 23 个水稻 TF 转录本，分别对应 23 个不同的基因座。每行列出 1–3 个 GSM 编号，合计 56 个。保留转录本后缀和原实验的家族标签。样本数不能用于推算独立生物学重复数。
- 56 条记录的附件栏均列出 narrowPeak 和 bigWig。示例见 [LOC_Os09g25060.1](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9030140)。实验采用 Nipponbare 的 MSU v7.0 参考。若以后使用峰，需先核对参考序列、对照、重复和峰质量。索引只列正向样本。[第 10 步](10_GSE299004_controls.md)单独提供同板对照的信号轨道。

| 其他研究 | 可查到的直接实验 | 当前限制 |
| --- | --- | --- |
| [GSE266156](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE266156) | OsWRKY11 DAP-seq，水稻 DNA，GFP-Halo 对照，有两份峰表 | [第 12 步](12_GSE266156.md)提供两份峰表和来源说明。峰表记录结合区间，不能当作 PFM 读入 |
| [日本晴冷响应研究](https://www.maxapress.com/article/doi/10.48130/tp-0026-0034) | [第 14 步](14_rice_cold_regulome.md)按论文表 1 区分 20 个新测 TF 和 3 个复用 TF | 合并峰表已使用重复或 motif 条件筛选。仅取新测分表时不要再次计入原件 |
| [GSE162312](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162312) | OsbZIP39 和 OsbZIP46 的 DAP-seq | 系列附件为 bigWig 信号轨道，未在该附件中确认可直接使用的矩阵 |
| [OsNIGT2 研究，图 6 及补充数据 S2](https://pmc.ncbi.nlm.nih.gov/articles/PMC12263960/) | 论文报告 OsNIGT2 的 DAP-seq 结合峰及富集 motif | 论文同时讨论 OsNIGT3，不能把 OsNIGT2 的图形直接赋给 OsNIGT3，也不从图形反推矩阵 |

其中 GSE162312 和 OsNIGT2 研究仅列作参考，本版没有对应的下载步骤。未评估这些实验与当前三库之间的所有重叠。到此停止，后续分析需另行决定证据取舍。
