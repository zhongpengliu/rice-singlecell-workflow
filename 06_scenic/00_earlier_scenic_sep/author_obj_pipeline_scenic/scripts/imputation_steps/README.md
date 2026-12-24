# NMF填补版pySCENIC

本目录把流程分成两个脚本：

1. `01_prepare_sketch_NMF_loom.R`
   - 合并8个器官的RNA counts。
   - 在每个 `tissue × sample × cell_type` 中选择代表性细胞。
   - 使用全部细胞拟合一次NMF，只重构被选中的Sketch细胞。
   - 输出供GRNBoost2使用的loom和细胞metadata。

2. `02_run_pySCENIC_imputed.slurm`
   - NMF代表性细胞运行GRNBoost2和ctx。
   - 使用合并后的CIS-BP 3.10 + PlantTFDB v5参考库。
   - 将regulon投射回全部原始单细胞并计算AUCell。

## 运行

```bash
micromamba activate singlecell

Rscript /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/scripts/imputation_steps/01_prepare_sketch_NMF_loom.R

mkdir -p /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/logs

sbatch /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/scripts/imputation_steps/02_run_pySCENIC_imputed.slurm
```

## 主要输出

```text
scenic/input_imputed_k50/
├── sketch_NMF_k50_for_GRN.loom
├── NMF_model_k50.rds
├── NMF_imputed_expression_k50.rds
├── expressed_candidate_TFs.txt
├── sketch_cell_metadata.csv
├── sketch_selection_summary.csv
├── gene_filter_summary.csv
└── run_summary.csv

scenic/results_imputed_k50/
├── 01_GRN_adjacencies.tsv
├── 02_regulons.tsv
└── 03_AUCell_all_original_cells.csv
```
