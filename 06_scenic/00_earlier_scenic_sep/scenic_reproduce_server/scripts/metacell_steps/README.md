# 非重叠 metacell pySCENIC

这条路线不进行 NMF 填补。它分别在 8 个器官对象中聚类相似细胞，并将同一聚类中的 RNA counts 求和。

流程：

```text
全部单细胞
  -> 8 个器官分别构建 metacell
  -> metacell counts 运行 GRNBoost2 和 ctx
  -> 得到 regulon
  -> 使用 metacell counts 运行 AUCell
```

## 第一步：生成 metacell 表达输入

```bash
micromamba activate singlecell
Rscript /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/metacell_steps/01_prepare_metacells.R
```

主要输出：

```text
scenic_reproduce/input_metacells/
├── 00-1.mc.mat.rds
├── 00-1.mc.metadata.csv
├── 00-2.mc_mat_for_step1.loom
└── Rice_motif_supported_TFs.txt
```

## 第二步：运行 pySCENIC

```bash
mkdir -p /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/logs
sbatch /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/metacell_steps/02_run_pySCENIC_metacells.slurm
```

结果保存在：

```text
scenic_reproduce/results_metacells/
├── 01_GRNBoost2_adjacencies.tsv
├── 02_ctx_regulons.tsv
├── 02_ctx.regulons.gmt
├── 02_ctx.regulons.txt
└── 03_metacells_regulon_AUC.csv
```

## 查看 regulon 和 TF–target 关系

```bash
singularity exec \
  --bind /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce:/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce \
  /public/home/liuzhongpeng/sif/aertslab-pyscenic-0.12.1.sif \
  python /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/metacell_steps/03_summarize_regulons.py
```

新增输出：

```text
scenic_reproduce/results_metacells/
├── 04_regulon_summary.tsv
└── 04_regulon_TF_target_pairs.tsv
```
