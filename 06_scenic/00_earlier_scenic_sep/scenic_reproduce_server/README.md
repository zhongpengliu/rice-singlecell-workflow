# 水稻 SCENIC 从头复现

服务器新目录：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce
```

本次采用 CIS-BP 3.10 + PlantTFDB v5 合并参考库和 metacell counts，
从原始参考文件整理开始，重新生成 TSS FASTA、参考注释、排名库、
metacell 表达输入和 pySCENIC 结果。每一步单独运行。

原有计算参数保留：metacell 使用 PCA 1:20、k=15、resolution=50、
min.cells=10；GRNBoost2/AUCell seed=1；ctx 使用标准剪枝。
这些是当前保存版本的参数，不应当作最早手工 UMAP 版本的参数。

## 目录

```text
scenic_reproduce/
├── README.md
├── 00_create_folders.sh             第一步：创建目录
├── 00_copy_original_inputs.sh       第二步：复制已下载的原始输入
├── scripts/
│   ├── prepare_gene_tss_fasta.py
│   ├── cisbp_steps/                01–04：整理 CIS-BP
│   ├── planttfdb_steps/            01–04：整理 PlantTFDB
│   ├── combined_reference_steps/   01–05：合并、验证、建排名库
│   └── metacell_steps/             01–03：表达输入、计算、汇总
├── reference/                      原始参考和新生成的参考库
├── input_metacells/                新生成的表达输入
├── results_metacells/              新生成的 pySCENIC 结果
├── logs/                           新作业日志
└── tools/                          建库工具
```

## 0. 创建目录并准备原始输入

上传代码包后，在服务器分别运行：

```bash
bash /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/00_create_folders.sh
```

```bash
bash /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/00_copy_original_inputs.sh
```

第二个脚本只复制原始参考资料及建库工具。缺少输入时会打印缺失路径并停止。
它不会复制旧排名库、旧 metacell 矩阵或旧结果。

沿用已有软件环境：`create_cistarget_databases` 用于建库，`singlecell`
用于 R；pySCENIC 使用 `/public/home/liuzhongpeng/sif/aertslab-pyscenic-0.12.1.sif`。
pySCENIC 的 Slurm 文件自动激活服务器已有的 `singularity` 环境。
第 7 步交互运行汇总前，也需激活该环境。

## 1. 提取 MSU7 TSS ±3 kb 序列

输入直接读取项目已准备的 MSU7 genome.fa 和 genes.gtf.gz；
输出写入新目录的 reference/Rice_gene_tss_updown3k.fasta。

```bash
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/prepare_gene_tss_fasta.py
```

## 2. 整理 CIS-BP

输入：新目录 CISBP_3.10_rice/original/ 中的关系表和 PWM。
输出：同一数据库 work/ 中间表和 final/ 的 .cb、motif/TF 列表及注释。
当前第 02 步已纳入一对多的全部有效 MSU7 候选。

按顺序逐条运行：

```bash
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/cisbp_steps/01_extract_CISBP_motif_TF_records.py
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/cisbp_steps/02_map_CISBP_TFs_to_MSU7.py
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/cisbp_steps/03_check_CISBP_motifs_and_PWM.py
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/cisbp_steps/04_build_CISBP_cb_and_annotations.py
```

MSU7 ID 验证读取项目现有的 reference/MSU7/raw/osa1_r7.all_models.gtf；
RAP–MSU 表读取新目录内的复制件。

## 3. 整理 PlantTFDB

输入：新目录 PlantTFDB_v5_rice/original/ 中的三个官网文件。
输出：该数据库的 work/ 中间表和 final/ 标准参考文件。

```bash
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/planttfdb_steps/01_extract_PlantTFDB_motif_TF_records.py
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/planttfdb_steps/02_extract_PlantTFDB_motif_matrices.py
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/planttfdb_steps/03_check_PlantTFDB_MSU7_inputs.py
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/planttfdb_steps/04_build_PlantTFDB_cb_and_annotations.py
```

## 4. 合并两库并建立排名库

01–04 输入新生成的两库 final/，输出合并库 work/ 和 final/。

```bash
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/combined_reference_steps/01_check_CISBP_PlantTFDB_finals.py
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/combined_reference_steps/02_compare_CISBP_PlantTFDB_motifs.py
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/combined_reference_steps/03_build_CISBP_PlantTFDB_combined_reference.py
python3 /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/combined_reference_steps/04_validate_CISBP_PlantTFDB_combined_reference.py
```

验证通过后，提交第 05 步：

```bash
sbatch /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/combined_reference_steps/05_build_combined_cisTarget_rankings.slurm
```

主要输出：

```text
/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/reference/Combined_CISBP310_PlantTFDBv5_rice/cistarget_db/Rice_TSS3kb_CISBP310_PlantTFDBv5.genes_vs_motifs.rankings.feather
```

等这项作业成功完成后再做第 5 步。`sbatch` 返回作业编号只说明已提交。

## 5. 制作 metacell 和 loom

输入：项目现有 Step14 的 8 个器官对象，以及本次新建的合并参考。

```text
/public/home/liuzhongpeng/rice_singlecell_atlas/results/analysis_2026/step14_merge_replicates_author_arc_raw/annotated_list.rds
```

此 RDS 是本次表达输入起点；本次不重新进行 Step13/Step14。

```bash
micromamba activate singlecell
Rscript /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/metacell_steps/01_prepare_metacells.R
```

内部调用同目录的 makeMetaCells.R。输出到新目录 input_metacells/：

```text
00-1.mc.mat.rds                  基因 × metacell counts，基因过滤前
00-1.mc.metadata.csv             metacell 名称及细胞数
Rice_motif_supported_TFs.txt     有 motif 支持且保留在表达矩阵中的 TF
00-2.mc_mat_for_step1.loom       基因过滤后的 pySCENIC 输入
```

## 6. 运行 pySCENIC

```bash
sbatch /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/metacell_steps/02_run_pySCENIC_metacells.slurm
```

该作业内部依次运行 GRNBoost2、ctx、GMT/TXT 转换和 AUCell。
只在同名新输出非空时跳过对应阶段；空 GRN 会停止后续计算。
Singularity 绑定新目录到容器内同名绝对路径。

输出到新目录 results_metacells/：

```text
01_GRNBoost2_adjacencies.tsv     候选 TF–target 及重要性
02_ctx_regulons.tsv             经 motif 富集和注释筛选的 regulon
02_ctx.regulons.gmt              至少 10 个 target 的 regulon 基因集合
02_ctx.regulons.txt              上述集合的文本版
03_metacells_regulon_AUC.csv     metacell × regulon 活性
```

AUCell 读取完整 ctx 结果；GMT 的至少 10 个 target 过滤不自动应用到 AUCell。

## 7. 汇总 regulon

等第 6 步成功后运行：

```bash
source /public/home/liuzhongpeng/miniconda3/etc/profile.d/conda.sh
conda activate /public/home/liuzhongpeng/miniconda3/envs/singularity
singularity exec \
  --bind /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce:/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce \
  /public/home/liuzhongpeng/sif/aertslab-pyscenic-0.12.1.sif \
  python /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/metacell_steps/03_summarize_regulons.py
```

新增结果：04_regulon_summary.tsv 和 04_regulon_TF_target_pairs.tsv。

## 如何解释复现结果

原始数据库版本和整理规则一致时，可以与此前报告的参考规模比较：
CIS-BP 1296 个有效 motif；PlantTFDB 259 个唯一 motif；合并库 1403 个
motif、804 个有 motif 支持的 TF、10498 条对应关系。这些是历史核对值，
不是本次已运行结果。若原始文件或映射表不同，规模也可能不同。

全部计算输出和日志均位于 scenic_reproduce/。唯一沿用的外部数据是
项目 MSU7 原始参考、Step14 RDS，以及已安装的软件环境/容器。
本地已核对脚本语法和路径对应；尚未在 HPC 运行本次流程。
