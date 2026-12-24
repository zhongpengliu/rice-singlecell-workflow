# 03_expression：metacell 表达矩阵

- 脚本：`scripts/03_expression/`（`01_build_metacells.R`、`02_validate_expression.py`、`run_03_expression.slurm`）；参数在 `scripts/config.yaml` 的 `parameters.expression`。
- 审查与决定：`00_notes/03_expression_review.md`（第八节是决定，第九节是结果）。
- 正式结果：作业 77517（2026-11-17 23:14–23:19，北京时间），验证通过。

## 做了什么

每个“器官 × 细胞类型 × 重复”子组里，在 Step14 的 PCA 1:20 上做 k-means（seed 42，目标 30 个细胞 / metacell）。少于 10 个细胞的 metacell 并入最近的 metacell，不丢细胞。同一 metacell 的原始 counts 相加，再做 log1p(CP10k)，写成 pySCENIC 用的 loom。

## `01_metacells/`

| 文件 | 内容 | 谁用 |
|---|---|---|
| `05_expression_for_scenic.loom` | 27,979 基因 × 3,520 metacell，log1p(CP10k)；行属性 `Gene`，列属性 `CellID` | **04 GRN、05 ctx、06 AUCell** |
| `06_grn_TF_list.txt` | 1,525 个 TF（04 的候选 TF ∩ 保留基因；其中有 motif 766 个） | **04 GRN** |
| `01_metacell_counts_raw.rds` | 原始求和 counts，全部 55,986 个基因 × 3,520 个 metacell（R dgCMatrix） | 需要原始 counts 时 |
| `02_metacell_metadata.tsv` | metacell ID、器官、细胞类型、重复、是否 unknown、细胞数、总 UMI、检出基因数、保留基因 UMI | 按组汇总 AUCell 等 |
| `03_cell_to_metacell.tsv` | 每个细胞 → metacell | 把结果映射回细胞 |
| `04_gene_filter.tsv` | 每个基因的检出比例、是否保留及原因、是否候选 TF / 有 motif 的 TF | 查某个基因为什么被去掉 |
| `07_partition_log.tsv` | 每个子组：细胞数、初始 k、合并次数、最终 metacell 数 | 核对 |
| `summary.txt`、`sessionInfo.txt` | 统计与 R 环境 | |

## `02_validation/validation_report.txt`

独立验证（pySCENIC 0.12.1 容器）：loom 可读、基因 ⊂ 排序库、每个细胞恰好分配一次、没有跨组的 metacell、56 个组都有、基因过滤复算一致、标准化值能还原为整数 counts。

## 重跑

先把 `03_expression/01_metacells`、`02_validation` 移到 `_archive/`（不要删），再：

```bash
cd /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep
sbatch scripts/03_expression/run_03_expression.slurm
```

测试用的小样本 config 在 `_scratch/03_test/config_test.yaml`（只处理 Tiller_Bud Bud_axis，输出在 `_scratch/03_test/`）。
