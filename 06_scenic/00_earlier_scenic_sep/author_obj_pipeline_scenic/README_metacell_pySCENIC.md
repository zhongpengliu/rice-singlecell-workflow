# Step23A-M / Step23B-M：用 metacell 准备水稻 pySCENIC 输入

这是参考 PBMC 示例另建的**探索路线**，保留原来的单细胞 Step23A/B/C 文件不变。PBMC 示例按 IFNB/对照分组；本项目没有该处理变量，因此按 `tissue + sample + cell_type` 分组，避免跨器官、跨生物学重复或跨细胞类型混合。

## 输入和计算

1. Step19 的 `eight_organs_before_network.rds`：包含 8 个器官的原始 RNA counts、共同 PCA、`tissue`、`sample` 和作者 `cell_type` 注释。新的脚本在内存中重新构建 metacells；不会覆盖 Step19 的 metacells。
2. 水稻 `Rice_gene_tss_updown3k.fasta` 和已核对的 `Rice_gene_tss_updown3k.genes_vs_motifs.rankings.feather`：限定基因 ID。Step23B-M 再用 pySCENIC 的读取器验证数据库。
3. `Rice_plantTFDB_TF_list.txt`：给后续 GRNBoost2 提供候选 TF；`rice_plantTFDB_motif.tbl` 供后续 ctx 将 motif 对应回 TF。

`MetacellsByGroups()` 在每个 `tissue × sample × cell_type` 分组内用 PCA 寻找 10 个近邻细胞，将这些细胞的原始 counts 平均。少于 30 个细胞的分组暂不构建；`group_cell_counts.csv` 会列出全部分组。随后对 metacell counts 做 `LogNormalize(scale.factor=10000)`，保留至少在 5 个 metacells 中表达、且存在于水稻数据库中的基因。这是对 PBMC 示例的独立适配参数，**不是作者论文报告的 pySCENIC 参数**。平均会降低零值比例，不等于推断出原来未测到的表达。

## 运行顺序

将本机的 `scripts/Step23A_Export_metacells_for_pySCENIC.R` 上传到集群已有的 `scenic/R/`，将 `scripts/Step23B_Metacells_to_loom.py` 上传到集群 `scenic/scripts/` 后运行：

```bash
micromamba activate singlecell
Rscript /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/R/Step23A_Export_metacells_for_pySCENIC.R

micromamba activate pyscenic-0.12.1
python /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/scripts/Step23B_Metacells_to_loom.py
cat /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/input_metacells/Step23B_metacell_input_check.json
```

主要输出在 `scenic/input_metacells/`：

- `metacells.rds`：全部 metacell 的 Seurat 对象和成员细胞信息。
- `group_cell_counts.csv`：哪些分组满足 30 细胞门槛。
- `metacell_RNA_data_filtered.rds`：用于 pySCENIC 的稀疏表达矩阵，行是基因、列是 metacell。
- `rice_SCENIC_metacell_expression.mtx.gz`、基因与 metacell ID 文本、metadata CSV：中间文件。
- `rice_SCENIC_metacells.loom`：GRNBoost2 和 ctx 的表达输入。
- `Step23B_metacell_input_check.json`：基因、metacell、TF 和数据库匹配数量。

**不要直接拿原来的 `Step23C_Run_pySCENIC_paper_method.slurm` 跑这个 loom**：原脚本固定使用单细胞 `scenic/input/`，且输出到 `scenic/results/`。如要继续 metacell 路线，应另建以 `input_metacells/` 为输入、独立结果目录的运行脚本。metacell 的 AUCell 活性属于 metacell；若需要每个原始细胞的活性，继续使用原单细胞路线，或另用同一 regulon 对原始细胞打分。
