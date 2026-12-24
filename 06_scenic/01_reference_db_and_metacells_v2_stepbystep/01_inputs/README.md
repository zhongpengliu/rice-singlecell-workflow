# 01_inputs：pySCENIC 五类输入说明

整理时间：2026-11-17（Asia/Shanghai）  
项目目录：`/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep`  
分析单元：每个器官的每个细胞类型内聚 metacell（`cell_type_within_organ_metacell`）

本目录只存放**路径清单和说明**，不复制、不改写原始大文件。绝对路径见同目录的 `manifest.yaml`。核对笔记见 `../00_notes/00_inputs.md`。

这五类输入可以按 pySCENIC 的三步来理解：先用表达数据推「谁可能调控谁」（GRN），再用 motif 证据筛掉没有结合位点支持的靶基因（cisTarget），最后给每个细胞打分（AUCell）。一句话概括：第 1、2 类负责坐标和 ID 对齐，第 3、4 类负责「TF 能结合哪段序列」的证据，第 5 类负责「TF 和靶基因在细胞里是否一起变化」。前四类会合在一起建成水稻的 cisTarget 排名库，第五类单独做成表达矩阵，两边在 ctx 那一步交汇。

---

## 1. 参考基因组与注释

**是什么**  
水稻 MSU7 版本的 DNA 序列和基因坐标。`genome.fa` 提供序列；GTF 告诉我们每个基因在哪条染色体、哪条链、转录起始位点（TSS）在哪儿。

**路径**

| 文件 | 绝对路径 | 大小 | 要点 |
|---|---|---|---|
| 基因组 FASTA | `/public/home/liuzhongpeng/rice_singlecell_atlas/reference/MSU7/MSU7/fasta/genome.fa` | 365 MB | 14 条序列：Chr1–Chr12、ChrUn、ChrSy，总长约 374.5 Mb |
| 整理后的 GTF | `/public/home/liuzhongpeng/rice_singlecell_atlas/reference/MSU7/MSU7/genes/genes.gtf.gz` | 9.7 MB | **55,986** 个基因（`LOC_Os` 55,801 个，ChrSy 89 个，ChrUn 96 个） |
| 原始 MSU7 GTF | `/public/home/liuzhongpeng/rice_singlecell_atlas/reference/MSU7/raw/osa1_r7.all_models.gtf` | 133 MB | 同样是 55,986 个基因、66,310 个转录本 |

两份 GTF 的 gene / transcript / exon / CDS 数目一致，是同一套注释的不同存放位置。提取 TSS 用 `genes.gtf.gz`，核对 TF ID 时用原始 GTF。

**用在哪一步**  
截取每个基因 TSS 上下游各 3 kb 的序列，作为启动子区去扫描 motif。这就是下一步 01 要做的事。

**注意**  
原始文件里的基因 ID 是下划线 `LOC_Os`。进入 pySCENIC 时，旧流程改成了连字符 `LOC-Os`（loom 和 feather 对下划线更敏感）。对外发布或和别的 MSU7 结果比对时，必须说明用的是哪一种。

---

## 2. RAP–MSU 对照表

**是什么**  
水稻有两套常用基因 ID：RAP 的 `Os01g0100100` 和 MSU 的 `LOC_Os01g01010`。CIS-BP、PlantTFDB 和表达矩阵用的 ID 不一定统一，这张表就是翻译词典，保证 motif 对应的转录因子能和表达矩阵里的基因对上。

**路径**  
`/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/reference/MSU7_motif_inputs/04_MSU7_ID_mapping/RAP-MSU.txt.gz`（253 KB）

文件头记录解压前最后修改于 2010-08-10，是 RAP-DB 的经典对照表，不是这次新下载的。共 **44,755** 行：

- 27,599 行一对一映射到一个 MSU 转录本
- 7,104 行对应多个 MSU 转录本，多数是同一基因的异构体
- 10,052 行没有 MSU 对应（第二列为空）

**用在哪一步**  
处理 CIS-BP / PlantTFDB 的 TF 名单、把 RAP ID 转成 `LOC_Os` 时使用。

**注意**  
转换时要去掉转录本后缀（`.1`、`.2`），并事先约定一对多时怎么取。约 1 万行 RAP 没有 MSU 对应，因此会丢掉或合并少量 TF。

---

## 3. CIS-BP 3.10（motif 的主要来源）

**是什么**  
回答「哪个 TF 对应哪个 motif，以及这个 motif 长什么样」。信息表给出 TF 与 motif 的对应关系和证据等级；PWM 文件夹是每个 motif 的位置权重矩阵（每个位置上 A/C/G/T 的偏好）。

**路径**

| 文件 | 绝对路径 | 要点 |
|---|---|---|
| 注释表 | `/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/reference/CISBP_3.10_rice/original/TF_Information_all_motifs_plus.txt` | 14,695 条水稻记录；1,537 个唯一 TF，1,534 个唯一 Motif_ID |
| PWM 目录 | `/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/reference/CISBP_3.10_rice/original/pwms_all_motifs` | 1,533 个 `.txt`，没有空文件 |

证据等级 `TF_Status`：

- **D（直接实验证据）**：61 条
- **I（按 DNA 结合域相似性推断）**：13,884 条
- **N（无 motif）**：750 条（旧流程已丢掉）

PWM 文件比唯一 Motif_ID 少 1 个，建库时要核对缺的那一个。PWM 格式是「每行一个位置，A/C/G/T 四列频率」。

**用在哪一步**  
建成水稻 cisTarget 排名库，并在 ctx 修剪 GRN 边时提供 motif 支持。

**注意**  
绝大多数是推断注释（I），真正有直接证据的只有 61 条。旧流程曾把推断关系的 `orthologous_identity` 写成 1，cisTarget 会把它们当成高置信直接注释放行。这次重做会保留证据等级，结果里分层报告，不能把 ctx 支持说成实验验证。

---

## 4. PlantTFDB v5（补充 motif + 水稻 TF 名单）

**是什么**  
有两个作用。一是补充 CIS-BP 没有覆盖的 motif；二是提供一份较全的水稻转录因子名单，GRN 这一步只把名单里的基因当作可能的调控者，其余基因只当靶基因。

**路径**

| 文件 | 绝对路径 | 要点 |
|---|---|---|
| motif（MEME 格式） | `/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/reference/PlantTFDB_v5_rice/original/Osj_TF_binding_motifs.meme.gz` | 269 个 motif（2016 年数据） |
| motif 信息表 | `/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/reference/PlantTFDB_v5_rice/original/Osj_TF_binding_motifs_information.txt` | 269 行，259 个不重复 Matrix_id |
| TF 名单 | `/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/reference/PlantTFDB_v5_rice/original/Osj_TF_list.txt.gz` | 2,408 个转录本，**1,862** 个不重复基因，56 个家族 |

motif 信息表里，物种都写成日本晴，但来源并不都是水稻：

- **257 条是从拟南芥等其他物种转移来的**
- **只有 12 条是水稻直接证据**（PMID:25215497）
- 实验方法包括 DAP、PBM、ChIP-seq、SELEX 等

**用在哪一步**  
与 CIS-BP 合并后建 cisTarget 库；TF 名单用于限制 GRN 的调控者集合。

**注意**  
有 motif 的条目里，跨物种转移占绝大多数。旧流程对转移关系设了 `orthologous_identity=0`，比 CIS-BP 那边更诚实。这次同样会保留来源信息。

---

## 5. 表达数据（Step14 单细胞图谱）

**是什么**  
已经注释好的水稻单细胞图谱：8 个器官、每个器官 2 个重复，共 **115,395** 个细胞，带作者标注的细胞类型。它决定「哪些 TF 和靶基因的表达是共变的」。单细胞数据很稀疏，所以会在每个器官的每个细胞类型内，把相近的细胞合并成 metacell，再送进 GRN。

**路径**  
`/public/home/liuzhongpeng/rice_singlecell_atlas/results/analysis_2026/step14_merge_replicates_author_arc_raw/annotated_list.rds`（4.4 GB，2026-09-14）

这是 8 个器官的 Seurat 对象列表。器官 × 细胞类型组合共 **56** 组。细胞数最少的是分蘖芽的 Bud_axis（171 个）；没有一组少于 50 个细胞。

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

**用在哪一步**  
做成表达矩阵（按细胞类型在器官内聚 metacell），进入 GRN、AUCell 和后续 RSS。

**注意**  
旧流程按整个器官聚 metacell，进入矩阵的是 114,089 个细胞（丢掉了小于 10 个细胞的小簇）。这次按细胞类型重新聚，不沿用旧的 organ-level loom。细胞类型名称来自作者注释，例如根里有 `epidermis_near_root_hair`，穗里有 `SP-unknown`，小穗里有 `Seed-unknown`；先按原样使用，解释结果时对 unknown 类要谨慎。本次没有把 4.4 GB 的 RDS 重新读进内存，细胞数来自 Step14 已有的汇总表。

---

## 软件环境（不复制，只记录路径）

这些工具都已核对可用，路径写在 `manifest.yaml` 的 `software` 一节：

- Singularity 3.8.6 + pySCENIC 0.12.1 镜像（`~/sif/aertslab-pyscenic-0.12.1.sif`）
- R 4.5.3（Seurat 5.5.1、arrow、SCopeLoomR）
- 建 cisTarget 库的 Python 3.10.21 和 `create_cisTarget_databases` 工具

登录节点的系统 Python（3.13.2）不要用来跑分析。

---

## 使用约定

1. 原料齐了，不必重新下载 CIS-BP、PlantTFDB 或参考基因组。
2. 后续脚本一律读取 `manifest.yaml` 里的绝对路径，不要把大文件拷进本目录。
3. Motif 证据以推断和跨物种转移为主，不能把 ctx 支持说成实验验证。
4. 基因 ID 在原始文件里是 `LOC_Os`；进入 pySCENIC 时很可能仍要改成 `LOC-Os`。
5. 下一步是 **01：从 GTF 和基因组提取每个基因 TSS 上下游 3 kb 的 FASTA**，结果写在新目录，不覆盖旧的 `scenic_v1`。
