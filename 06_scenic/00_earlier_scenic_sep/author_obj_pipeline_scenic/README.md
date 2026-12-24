# Step23：按照论文方法运行pySCENIC

当前已完成及待检查的参考文件准备步骤，先看 [README_00_参考文件准备.md](README_00_参考文件准备.md)。本页从表达矩阵导出和 pySCENIC 计算继续。

## 集群工作目录

所有SCENIC脚本和计算结果集中在：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic/
├── scripts/    Step23和参考序列制作脚本
├── reference/  水稻TF名单、motif、TSS序列和ranking数据库
├── input/      导出的表达矩阵、细胞信息及loom
├── results/    GRN、regulon和AUCell结果
├── activity/   按作者注释汇总的regulon活性
└── logs/       Slurm日志
```

首次在集群创建目录：

```bash
mkdir -p /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/{scripts,reference,input,results,activity,logs}
```

本机的脚本放在本目录的 `scripts/`。本机已准备的PlantTFDB motif文件仍保存在相邻的 `reference/pyscenic_rice/`，上传时放入集群 `scenic/reference/`。现有 `.cb`、TF名单和注释表已经生成。2026-09-17 集群已经完成 motif 扫描，但这次输出为 `regions_vs_motifs`；下节说明如何核对并生成 pySCENIC 所需的基因版文件。

## 已完成扫描后的下一步：核对数据库类型

FASTA 中每个标题是唯一的基因 ID。此前建库命令没有使用 `-g`，所以建库工具把这些 ID 标为 `regions`，生成了 `Rice_gene_tss_updown3k.regions_vs_motifs.rankings.feather`。排名计算本身已经完成，无需重新扫描 269 个 motif；但不能仅看文件名就假定数据库可用于 pySCENIC。

[Step23_1_Convert_region_rankings_to_genes.py](scripts/Step23_1_Convert_region_rankings_to_genes.py) 会先检查数据库类型、数据库 ID 与 FASTA 标题完全一致、motif ID 与列表完全一致，然后复制排名库为 `genes_vs_motifs` 并重新读取验证。原 `regions_vs_motifs` 文件保持不变，数值也不变。先从本机上传脚本，再在集群已经安装的建库环境运行：

```bash
scp /Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/rice_analysis_2026/author_obj_pipeline/scenic/scripts/Step23_1_Convert_region_rankings_to_genes.py \
  liuzhongpeng@10.33.34.238:/public/home/liuzhongpeng/rice_singlecell_atlas/scenic/scripts/

micromamba activate create_cistarget_databases
python /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/scripts/Step23_1_Convert_region_rankings_to_genes.py \
  --scenic-dir /public/home/liuzhongpeng/rice_singlecell_atlas/scenic
```

输出应为 `基因：55986；motif：269`，并生成 `Rice_gene_tss_updown3k.genes_vs_motifs.rankings.feather`。若 ID 核对失败，脚本会停止；此时不要改名绕过检查。随后按下文运行 Step23A 导出表达矩阵、Step23B 检查 gene DB 与表达基因的交集。Step23B 通过后再提交 Step23C。

## 结论和运行顺序

当前主路线按照论文Methods执行：使用Step19已经保存的RNA LogNormalize表达，运行pySCENIC 0.12.1、GRNBoost2、cisTarget和AUCell。

```text
Step23A  导出LogNormalize表达和作者注释
   ↓
Step23B  检查水稻参考、基因ID并生成loom
   ↓ 检查通过后才能提交昂贵计算
Step23C  GRNBoost2 → ctx → AUCell
   ↓
Step23D  提取AUC并按器官、样本、细胞类型汇总
```

本页的论文复现路线使用单细胞表达矩阵。hdWGCNA 的 `datExpr`、MEs 和器官平均表达矩阵不能直接代替该输入；hdWGCNA 与 SCENIC 是两条独立分析路线。

如果希望像 PBMC 教程那样**另做 metacell 版输入**，请看 [README_metacell_pySCENIC.md](README_metacell_pySCENIC.md)。该路线会重新按器官、重复和作者细胞类型构建 metacells，与本页的单细胞论文复现路线分别保存。

## 论文Methods与作者公开脚本的差异

论文Methods写明：pySCENIC 0.12.1；输入为 `LogNormalize(scale.factor = 10000)` 的scRNA表达；GRNBoost2使用 `n_jobs = 8` 和 `seed = 42`；后续使用pySCENIC默认设置。

作者公开的09脚本使用名称中带count的loom，GRN使用30个worker且没有设置seed，ctx加入 `--no_pruning`，AUCell设置 `seed = 777`。`--no_pruning`表示进行motif富集但不根据顺式调控证据修剪靶基因，因此不能将它描述为标准的motif剪枝regulon。

本流程以论文Methods为主：8个worker、seed 42、ctx默认剪枝。计算模式使用官方当前示例中的 `custom_multiprocessing`，比旧脚本的Dask模式更稳。原始作者脚本仍完整保存在：

[09.Construction_gene_regulatory_networks_with_PySCENIC.sh](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/author_original_code/09.Construction_gene_regulatory_networks_with_PySCENIC.sh)

## 需要先准备的水稻参考

服务器上建立：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic/reference/
├── Rice_plantTFDB_TF_list.txt
├── rice_plantTFDB_motif.tbl
└── Rice_gene_tss*.genes_vs_motifs.rankings.feather
```

作者服务器中的 `/data2/...` 路径不能直接在你的服务器使用。

如果没有feather数据库，需要用作者的Step08思路，以MSU7基因TSS上下游3 kb序列、水稻motif文件和motif列表建立水稻cisTarget数据库：

[08.Create_the_ranking_and_score_database.sh](/Users/liuzhongpeng/Desktop/Single_cell_multiomics_in_rice/author_original_code/08.Create_the_ranking_and_score_database.sh)

表达矩阵、TF名单、motif注释和feather数据库必须使用一致的基因ID体系。遇到 `LOC-Os`、`LOC_Os`、`Os` 前缀差异时，先查看交集结果，再建立可靠映射；不能为了通过检查而直接批量替换。

## 一次性安装环境

官方文档当前稳定版为pySCENIC 0.12.1。建议固定独立环境：

```bash
eval "$(micromamba shell hook --shell bash)"
micromamba create -n pyscenic-0.12.1 python=3.10 pip -y
micromamba activate pyscenic-0.12.1
python -m pip install "pyscenic==0.12.1" loompy scipy h5py
pyscenic -h
```

安装和命令格式可对照[pySCENIC官方文档](https://pyscenic.readthedocs.io/en/latest/installation.html)。固定环境或官方容器比在已有复杂Python环境中混装更容易复现。

## Step23A：导出论文使用的表达类型

运行：

```bash
Rscript /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/scripts/Step23A_Export_LogNormalize_for_pySCENIC.R
```

输入是Step19保存的：

```text
single_cell_RNA_data_all_genes.rds
single_cell_metadata.csv
```

该RNA data由 `NormalizeData` 默认的 `scale.factor = 10000` 得到。脚本只在Step23输入副本中删除少于3个细胞检出的基因；这是本流程记录明确的实用过滤，不是论文Methods报告的参数。

## Step23B：生成loom并检查参考

先激活pySCENIC环境，再运行：

```bash
python /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/scripts/Step23B_Create_loom_and_check.py \
  --input-dir /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/input \
  --reference-dir /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/reference \
  --output /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/input/rice_SCENIC_expression.loom
```

然后查看：

```bash
cat /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/input/Step23B_input_check.json
```

重点关注：

- `genes`和`cells`是否符合预期；
- `expressed_TFs`是否为合理数量；
- 每个数据库的 `expression_overlap_percent` 是否足够高；
- `estimated_float64_dense_GiB`，它只是单个float64稠密矩阵的底盘内存，不包括多进程和中间对象。

Step23B默认要求至少匹配100个表达TF，并要求表达基因与每个feather数据库的重叠率至少达到80%。这是避免基因ID错误后仍提交长时间任务的安全检查，并不是论文报告的生物学阈值。若检查失败，应先查看具体ID，不要直接降低阈值。

只有基因ID交集合理、loom细胞数与Step19一致时，才提交Step23C。

## Step23C：提交pySCENIC

```bash
cd /public/home/liuzhongpeng/rice_singlecell_atlas
sbatch scenic/scripts/Step23C_Run_pySCENIC_paper_method.slurm
```

查看状态和日志：

```bash
squeue -u "$USER"
tail -f /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/logs/pyscenic.JOBID.out
tail -f /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/logs/pyscenic.JOBID.err
```

三个阶段分别生成：

```text
rice_SCENIC.adjacencies.tsv   TF与候选靶基因关系
rice_SCENIC.regulons.csv      motif支持并经过默认剪枝的regulons
rice_SCENIC.aucell.loom       每个细胞的regulon AUC活性
```

脚本会检查每个文件非空，并从已完成阶段继续。不要删除已完成的邻接表，否则需要重新运行最耗时的GRNBoost2。

## Step23D：提取AUC并汇总作者注释

```bash
python /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/scripts/Step23D_Extract_regulon_activity.py \
  --auc-loom /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/results/rice_SCENIC.aucell.loom \
  --metadata /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/input/rice_SCENIC_cell_metadata.csv \
  --output-dir /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/activity
```

输出包括完整的“细胞 × regulon”AUC HDF5矩阵，以及按器官、样本、细胞类型和“器官 × 细胞类型”计算的平均AUC表。

## 内存提醒

这批数据约有11.5万个细胞。pySCENIC的部分ctx和AUCell过程可能将表达矩阵转换为稠密形式，实际内存会远高于loom文件大小。Step23B会先报告一个float64稠密矩阵的理论底盘；Step23C当前申请300 GB内存并使用8个worker，与论文线程数一致。

如果Step23B显示基因过多或稠密底盘已经很大，先把JSON结果发回来评估，不要直接降低Slurm内存或盲目增加worker数量。

## 运行到哪一步时需要停下来检查

第一次应只运行Step23A和Step23B。把 `Step23B_input_check.json` 的内容检查清楚后，再提交Step23C。这一步可以及时发现水稻参考缺失、基因ID不匹配和内存风险，避免浪费数天计算资源。
