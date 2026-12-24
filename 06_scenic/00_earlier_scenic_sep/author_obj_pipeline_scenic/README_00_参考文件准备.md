# Step 23.0：水稻 pySCENIC 参考文件准备

这份说明只覆盖 **cisTarget 建库前**的准备工作。完整的表达矩阵导出、GRNBoost2、ctx 和 AUCell 流程见 [README.md](README.md)。`rankings.feather` 尚未生成。

## 当前进度（2026-09-17）

- 集群已用 MSU7 `genome.fa` 和 `genes.gtf.gz` 生成 `Rice_gene_tss_updown3k.fasta`。用户报告有 **55,986 条**序列；首条 `ChrSy.fgenesh.gene.1` 是 GTF 中的非 `LOC-Os` 基因，另已查到 `LOC-Os01g01010` 等常规基因 ID。完整的基因 ID 交集还没有检查。
- 本机 PlantTFDB 日本晴水稻 MEME 文件已转换为 **269 个 `.cb`**、269 行 motif ID 列表及 269 行注释（加一行表头）。TF 名单有 **1,862 个基因**。
- 集群参考检查已通过：**55,986 个 FASTA 基因（序列长 4,144–6,001 bp）、269 个 `.cb`、269 个 motif ID、269 行注释、1,862 个 TF**；269 个 motif 对应的 TF 全部在 FASTA 中。
- 尚未运行 Cluster-Buster/cisTarget 建库，因此当前没有 `rankings.feather`。

## 文件放在哪里

本机的原始下载和已生成 motif 文件：

```text
rice_analysis_2026/author_obj_pipeline/reference/pyscenic_rice/
├── Osj_TF_list.txt.gz                     PlantTFDB 原始 TF 表
├── Osj_TF_binding_motifs.meme.gz          PlantTFDB 原始 motif 概率矩阵
├── Osj_TF_binding_motifs_information.txt  motif 与 TF 的对应信息
├── Rice_plantTFDB_TF_list.txt             去重后的 TF 基因名单
├── Rice_cisbp_motifs_list.txt             motif ID 列表；文件名沿用作者叫法
├── rice_plantTFDB_motif.tbl               motif–TF 注释表
└── motifs_cb_format/                      269 个 Cluster-Buster .cb
```

集群的统一工作目录：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic/
├── scripts/    本目录的 Python、R 和 Slurm 脚本
├── reference/  上述 motif 文件、TSS FASTA 和未来的 rankings.feather
├── input/      以后导出的单细胞表达与 loom
├── results/    以后生成的 GRN、regulon 和 AUC
├── activity/   以后按作者注释汇总的活性
└── logs/       Slurm 日志
```

## 1. 基因区域：MSU7 → TSS FASTA

脚本：[scripts/prepare_gene_tss_fasta.py](scripts/prepare_gene_tss_fasta.py)。它读取与 RNA 计数一致的这两个集群文件：

```text
reference/MSU7/MSU7/fasta/genome.fa
reference/MSU7/MSU7/genes/genes.gtf.gz
```

只处理 GTF 中的 `gene` 行。正链的 TSS 取 `start`，负链取 `end`；每个基因以 TSS 为中心，截取左右各 3,000 bp，通常为 **6,001 bp**。靠近染色体边缘时截短。FASTA 标题中 `LOC_Os` 转成表达矩阵所用的 `LOC-Os`。这会包含 TSS 附近的一部分基因序列，**不是**“基因上游 3 kb + 基因下游 3 kb、排除基因内部”。

集群运行命令（此步已报告完成；输出存在时脚本会拒绝覆盖）：

```bash
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/scripts/prepare_gene_tss_fasta.py
```

输出：`scenic/reference/Rice_gene_tss_updown3k.fasta`。

作者仓库 [README 的 Step 08](https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice/blob/master/README.md) 用“gene TSS ±3 kb”描述这种输入；[作者建库脚本](https://github.com/dongwei-2023/Single_Cell_Multiomics_in_Rice/blob/master/08.Create_the_ranking_and_score_database.sh) 只引用现成 FASTA，没有公开其制作命令。因此这里的坐标实现是**可复现的重建方法**，不能声称与作者私有 FASTA 逐碱基完全相同。

## 2. TF 名单：原始表 → 每行一个基因

原始文件来自 [PlantTFDB v5.0 日本晴水稻 TF 表](https://planttfdb.gao-lab.org/download/TF_list/Osj_TF_list.txt.gz)。[scripts/Step23_0_Prepare_TF_list.py](scripts/Step23_0_Prepare_TF_list.py) 读取 `Gene_ID` 列，去除转录本重复，排序并把 `LOC_Os` 改为 `LOC-Os`；原始 2,408 条 TF 记录得到 1,862 个基因。

在**含原始文件、尚无输出文件的新目录**重建时运行：

```bash
python3 scenic/scripts/Step23_0_Prepare_TF_list.py \
  --reference-dir /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/reference
```

当前已有 `Rice_plantTFDB_TF_list.txt`，所以不需要重跑；脚本会阻止覆盖。原始文件校验与处理记录见 [README_TF_list.md](../reference/pyscenic_rice/README_TF_list.md)。

## 3. Motif：MEME → `.cb`、motif 列表、注释表

原始 MEME 和信息表来自 [PlantTFDB 下载页](https://planttfdb.gao-lab.org/download.php)。[scripts/Step23_0_Prepare_motifs.py](scripts/Step23_0_Prepare_motifs.py) 执行以下工作：

1. 从 `MOTIF <Gene_id> <Matrix_id>` 和后续概率矩阵读取一个 motif；检查信息表的基因和矩阵编号一致。
2. 对每个位置按 **A、C、G、T** 顺序，计算 `MEME 概率 × nsites`，写成一个 `.cb` 文件。比如 `0.45 × 440 = 198`。它是近似频数，因为 MEME 概率经过舍入。
3. 以唯一的 `Gene_id` 命名 `.cb` 和 motif 列表；`MP...` 矩阵编号会重复，直接用它命名可能覆盖文件。
4. 生成 `rice_plantTFDB_motif.tbl`，把 motif ID 对应到表达矩阵使用的 `LOC-Os...` TF ID。

在**含两个原始 PlantTFDB 文件、尚无 `.cb`/列表/注释表的新目录**重建时运行：

```bash
python3 scenic/scripts/Step23_0_Prepare_motifs.py \
  --reference-dir /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/reference
```

当前 269 个 `.cb` 已在本机生成；上面命令只是完整复现方法，**不要在现有输出目录重跑**。原先实际使用的转换脚本也保留在 [prepare_motifs.py](../reference/pyscenic_rice/prepare_motifs.py)。

`Rice_cisbp_motifs_list.txt` 的文件名沿用作者脚本，但这些 motif **来自 PlantTFDB，不是 CIS-BP 原始集**。`.tbl` 中 `motif_similarity_qvalue=0`、`orthologous_identity=0` 是适配 pySCENIC 格式的占位值，**不是测得的显著性或同源性**。这些 `.cb` 也不是作者公开 PFM 的精确副本；详细数值核对见 [README_motifs.md](../reference/pyscenic_rice/README_motifs.md)。

## 4. 上传和检查集群参考

若 `.cb` 子目录尚未创建，先在 **Mac** 上运行：

```bash
ssh liuzhongpeng@10.33.34.238 \
  'mkdir -p /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/reference/motifs_cb_format'
```

三个文本文件已报告上传成功；只需补传 `.cb`：

```bash
LOCAL=/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/reference/pyscenic_rice
scp "$LOCAL"/motifs_cb_format/*.cb \
  liuzhongpeng@10.33.34.238:/public/home/liuzhongpeng/rice_singlecell_atlas/scenic/reference/motifs_cb_format/
```

在 **Mac** 上传本阶段的三个 Python 脚本（已在集群的 TSS 脚本不受影响）：

```bash
scp /Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/scripts/Step23_0_*.py \
  liuzhongpeng@10.33.34.238:/public/home/liuzhongpeng/rice_singlecell_atlas/scenic/scripts/
```

然后在**集群**运行只读检查：

```bash
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/scripts/Step23_0_Check_reference.py \
  --reference-dir /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/reference
```

检查脚本**只读、不修改文件**。它核对 55,986 个 FASTA 基因、269 个 `.cb`、269 个 motif 列表 ID、269 行注释、1,862 个 TF，并逐个检查 `.cb` 文件名/标题及四列频数；最后报告 motif 对应 TF 有多少出现在 FASTA 中。若其中一项缺失或不一致，会直接报错。

## 5. 下一步：建立 cisTarget rankings 数据库

输入检查已经通过；运行 [Step23_1_Build_cisTarget_rankings.slurm](scripts/Step23_1_Build_cisTarget_rankings.slurm) 后，才会生成 `Rice_gene_tss_updown3k.genes_vs_motifs.rankings.feather`。脚本沿用作者公开 Step 08 的 `-f`（FASTA）、`-M`（`.cb` 目录）、`-m`（motif ID 列表）、`-o`（输出前缀）和 `-t`（线程数），并补充 `-g '^'` 把 FASTA 标题中的基因 ID 原样标记为**基因型**数据库；另设置 `-s 42` 固定并列分数的随机排序。不加 `-g` 时，上游工具会把相同的 FASTA 标题视为区域 ID，生成 `.regions_vs_motifs`，不适合后续 pySCENIC 基因集合富集。

脚本预期建库程序位于 `scenic/tools/create_cisTarget_databases/`，且 `create_cistarget_databases` 环境中可以运行 `cbust`。**`micromamba activate` 只负责进入已有环境；新环境必须先创建。** 在集群依次运行以下命令，依照[建库工具官方安装说明](https://github.com/aertslab/create_cisTarget_databases#installation)准备源码、Python 依赖和 Cluster-Buster：

```bash
mkdir -p /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/tools
git clone https://github.com/aertslab/create_cisTarget_databases \
  /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/tools/create_cisTarget_databases

eval "$(micromamba shell hook --shell bash)"
micromamba create -n create_cistarget_databases -c conda-forge -y \
  'python=3.10' 'numpy=1.21' 'pandas>=1.4.1' \
  'pyarrow>=7.0.0' 'numba>=0.55.1' python-flatbuffers
micromamba activate create_cistarget_databases

# Cluster-Buster 的预编译程序放进新环境的 bin/。
wget -O "${CONDA_PREFIX}/bin/cbust" \
  https://resources.aertslab.org/cistarget/programs/cbust
chmod +x "${CONDA_PREFIX}/bin/cbust"
```

这里的 `-c conda-forge` 是给 micromamba 指定软件包来源；具体软件版本约束来自官方文档。此任务只扫描 motif，不需要安装官方文档中供其他类型建库使用的 UCSC `liftOver` 和 `bigWigAverageOverBed`。先确认建库程序、Python 依赖和 `cbust` 均可用，避免提交后立即失败：

```bash
test -f /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/tools/create_cisTarget_databases/create_cistarget_motif_databases.py
eval "$(micromamba shell hook --shell bash)"
micromamba activate create_cistarget_databases
command -v cbust
python -c 'import numpy, pandas, pyarrow, numba, flatbuffers; print("Python 依赖正常")'
```

若预编译的 `cbust` 在计算节点提示无法执行，再按官方文档的“Compile from source”步骤编译，不要修改 motif 或 FASTA 来规避环境问题。

然后在 **Mac** 上传脚本：

```bash
scp /Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/scripts/Step23_1_Build_cisTarget_rankings.slurm \
  liuzhongpeng@10.33.34.238:/public/home/liuzhongpeng/rice_singlecell_atlas/scenic/scripts/
```

在**集群**提交：

```bash
sbatch /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/scripts/Step23_1_Build_cisTarget_rankings.slurm
```

脚本会先重复只读参考检查，再计算并验证 rankings 文件非空。建库程序也会生成 scores Feather 文件；不要把 scores 文件误当成 pySCENIC `ctx` 所需的 rankings 文件。完整输出确认后，再继续 Step23A/Step23B/Step23C。当前仅准备了脚本，**尚未在集群安装建库程序或提交计算**。
