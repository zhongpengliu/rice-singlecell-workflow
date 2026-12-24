# 00_inputs：原料核对笔记

核对时间：2026-11-17 15:27–15:40（Asia/Shanghai，主机 admin1）  
新项目目录：`/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep`  
原则：只读取这些已有文件，不复制、不改写。路径清单见 `../01_inputs/manifest.yaml`。  
原始核对日志：`00_inputs_check.log`（其中对 `osa1_r7.all_models.gtf` 的「唯一 ID」统计因登录节点过慢被中止；该文件的 gene 特征数已在前面统计完成，不影响结论）。

`00_inputs` 本身不计算，只是一份原料清单。SCENIC 后面用到的东西分成五类，外加一套软件环境。本次核对结果：**五类原料和软件全部存在，没有缺失文件。**

---

## 1. 水稻参考基因组（MSU7）

用来提取每个基因转录起始位点（TSS）上下游 3 kb 的序列，后面拿这些序列去扫描 motif，建成水稻自己的 cisTarget 排名库。

| 文件 | 路径 | 大小 | 要点 |
|---|---|---|---|
| 基因组 FASTA | `reference/MSU7/MSU7/fasta/genome.fa` | 365 MB（2026-08-29） | 14 条序列：Chr1–Chr12、ChrUn、ChrSy，总长约 374.5 Mb |
| Cell Ranger 风格 GTF | `reference/MSU7/MSU7/genes/genes.gtf.gz` | 9.7 MB | **55,986** 个 gene（唯一 `gene_id` 也是 55,986）：`LOC_Os` 55,801 个，ChrSy 89 个，ChrUn 96 个 |
| 原始 MSU7 注释 | `reference/MSU7/raw/osa1_r7.all_models.gtf` | 133 MB | 同样是 55,986 个 gene、66,310 个 transcript，来源都标为 `MSU_osa1r7` |

这两份 GTF 的 gene / transcript / exon / CDS 数目一致，看起来是同一套 MSU7 注释的不同存放位置：一份给 Cell Ranger 用（压缩），一份是原始文本。旧流程里提取 TSS 用的是 `genes.gtf.gz`，核对 TF ID 时用 `osa1_r7.all_models.gtf`。

注意：这些文件里的基因 ID 是 `LOC_Os...`（下划线）。旧的 pySCENIC 流程后来改成了 `LOC-Os...`（连字符），因为 loom 和 feather 对下划线更敏感。对外发布或和别的 MSU7 结果比对时，必须说明用的是哪一种。

---

## 2. RAP–MSU 对照表

CIS-BP / PlantTFDB 里的 TF 有的用 RAP 编号（`Os01g...`），有的已经是 `LOC_Os`。这张表用来把 RAP ID 转成 MSU ID。

- 路径：`scenic_reproduce/reference/MSU7_motif_inputs/04_MSU7_ID_mapping/RAP-MSU.txt.gz`（253 KB）
- 文件头里记录解压前最后修改于 2010-08-10，是 RAP-DB 的经典对照表，不是这次新下的。
- 共 **44,755** 行（第一列 RAP ID）：
  - 27,599 行一对一映射到一个 MSU 转录本（如 `Os01g0100200 → LOC_Os01g01019.1`）
  - 7,104 行对应多个 MSU 转录本，多数是同一基因的不同异构体（如 `LOC_Os01g01010.1, LOC_Os01g01010.2`）
  - 10,052 行没有 MSU 对应（第二列为空）

后面做 TF ID 转换时，要去掉转录本后缀（`.1`、`.2`），并明确一对多时怎么取。

---

## 3. CIS-BP 3.10 的水稻 motif

这是水稻 motif 的主要来源，回答「哪个 TF 对应哪些 motif、motif 长什么样」。

- 目录：`scenic_reproduce/reference/CISBP_3.10_rice/original/`
- 注释表：`TF_Information_all_motifs_plus.txt`（3.6 MB，文件日期 2026-05-08）
  - 14,695 条记录，物种全部是 `Oryza_sativa`
  - 1,537 个唯一 TF，1,534 个唯一 Motif_ID
  - 证据等级 `TF_Status`：**D（直接）61 条，I（推断）13,884 条，N（无 motif）750 条**
  - 旧流程保留了 D+I 共 13,945 条，丢掉了 N
- PWM 目录：`pwms_all_motifs/`，1,533 个 `.txt` 文件，没有 0 字节空文件。唯一 Motif_ID 是 1,534，比 PWM 文件多 1 个，建库时要对一下缺的那一个。
- PWM 格式是「每行一个位置，A/C/G/T 四列频率」。

务必记住：这里绝大多数是推断注释（I），真正有直接证据的只有 61 条。旧流程曾把推断关系的 `orthologous_identity` 写成 1，cisTarget 会把它们当成高置信直接注释放行。这次重做时，证据等级必须保留下来，后面分层报告。

---

## 4. PlantTFDB v5 的水稻 motif 和 TF 列表

用来补充 CIS-BP 没有覆盖的水稻 TF，并提供一份较全的水稻 TF 名单。

- 目录：`scenic_reproduce/reference/PlantTFDB_v5_rice/original/`
- `Osj_TF_binding_motifs.meme.gz`：MEME 4.4 格式，**269** 个 motif（2016 年的数据）
- `Osj_TF_binding_motifs_information.txt`：269 行，对应 259 个不重复的 Matrix_id（有的矩阵被多个 TF 共用）
  - 物种都写成日本晴（Oryza sativa subsp. japonica）
  - 实验方法：DAP 178，PBM 69，ChIP-seq 8，SELEX 7，ampDAP 5，ChIP-chip 2
  - 来源：**257 条是从其他物种转移来的**（Datasource 为 PlantTFDB，例如 from Arabidopsis），**只有 12 条是水稻直接证据**（PMID:25215497）
- `Osj_TF_list.txt.gz`：2,408 个 TF 转录本，对应 **1,862** 个不重复的 `Gene_ID`，56 个家族（最多的是 bHLH、NAC、ERF、bZIP、C2H2）

和 CIS-BP 一样：有 motif 的条目里，跨物种转移占绝大多数。旧流程对转移关系设了 `orthologous_identity=0`，这比 CIS-BP 那边更诚实。

---

## 5. 表达数据（Step14）

- 主文件：`results/analysis_2026/step14_merge_replicates_author_arc_raw/annotated_list.rds`（4.4 GB，2026-09-14）
- 这是 8 个器官的 Seurat 对象列表，带作者的细胞类型注释，每个器官 2 个重复。
- Step14 汇总：**115,395** 个细胞（每个样本的 `zero_RNA_excluded` 都是 0）。
- 器官 × 细胞类型组合共 **56** 组。细胞数最少的是分蘖芽的 Bud_axis（171 个，两个重复分别为 91 和 80）；没有一组少于 50 个细胞。

| 器官 | 细胞数 | 细胞类型数 |
|---|---:|---:|
| Culm | 19,740 | 6 |
| Flag_Leaf | 4,394 | 5 |
| Leaf | 13,771 | 6 |
| Root | 31,108 | 9 |
| SAM | 13,791 | 7 |
| Tiller_Bud | 8,858 | 8 |
| SP | 17,457 | 10 |
| Spikelet | 6,276 | 5 |
| 合计 | 115,395 | 56 |

完整的器官 × 细胞类型 × 重复计数见本目录的 `00_inputs_check.log`，也写在各器官目录的 `cell_type_counts_by_replicate.csv` 里。

和旧 SCENIC 流程的差别：旧流程按「整个器官」聚 metacell，进入 metacell 的细胞是 114,089 个（比 115,395 少 1,306 个，主要是因为丢掉了细胞数 < 10 的小簇）。这次约定改成「每个器官的每个细胞类型内」再聚 metacell，所以会重新做 06，不沿用旧的 organ-level loom。

细胞类型名称来自作者注释（`cell_type`），例如根里有 `epidermis_near_root_hair`，穗（SP）里有 `SP-unknown`，小穗里有 `Seed-unknown`。这些标签先按原样使用，解释结果时再小心对待 unknown 类。

本次没有重新把 4.4 GB 的 RDS 读进内存；细胞数与类型统计来自 Step14 已经写好的汇总表，和 RDS 是同一套结果。

---

## 6. 软件环境（全部可用）

| 工具 | 路径 | 版本 |
|---|---|---|
| Singularity | `~/miniconda3/envs/singularity/bin/singularity` | 3.8.6 |
| pySCENIC 镜像 | `~/sif/aertslab-pyscenic-0.12.1.sif` | 0.12.1（2023-08-25 从 Docker 构建） |
| Rscript（单细胞环境） | `~/.local/share/mamba/envs/singlecell/bin/Rscript` | R 4.5.3；Seurat 5.5.1，arrow 25.0.0，SCopeLoomR 0.13.0，yaml 2.3.12 |
| 建库 Python | `~/.local/share/mamba/envs/create_cistarget_databases/bin/python` | 3.10.21 |
| create_cisTarget_databases | `scenic_reproduce/tools/create_cisTarget_databases` | 工具齐全，含 `create_cistarget_motif_databases.py` |

登录节点系统 Python 是 3.13.2，**不要用它跑 pySCENIC 或建库**，一律用上面的 SIF 或指定环境。

---

## 这一步之后记住的几件事

1. 原料齐了，不必重新下载 CIS-BP、PlantTFDB 或参考基因组。
2. Motif 证据以推断和跨物种转移为主，不能把 ctx 支持说成实验验证。
3. 基因 ID 在原始文件里是 `LOC_Os`；进入 pySCENIC 时很可能仍要改成 `LOC-Os`。
4. 下一步是 **01：从 MSU7 GTF + 基因组提取 TSS ±3 kb 的 FASTA**，供后面扫描 motif。旧流程这一步 9 秒钟就跑完，结果在 `workflow_singlecell/results/scenic_v1/01_tss/`。这次在新目录重做，不覆盖旧结果。
