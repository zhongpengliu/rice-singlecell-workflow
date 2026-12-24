> 文件已按流程归类。请先阅读 [分类总说明](../../README_分类说明.md)。本文中未带目录的脚本名，请到同流程的 `scripts/` 或 `legacy_scripts/` 查找；服务器输入和结果路径保持原样。

# Step 14D：CellBender版各阶段细胞数与作者比较

脚本：`../scripts/Step14D_Compare_author_cell_counts_CellBender_v5.R`。

另有 `../../author_obj_pipeline/scripts/Step14D_Extract_author_cell_counts_by_replicate.R`，用于直接读取作者obj，重新统计`tissue + sample`的细胞数。输出16个原始sample的分重复表和8器官的Rep1、Rep2、Total表，保存在`results/analysis_2026/step14D_author_reference/`。它按当前obj已知样本名末尾的1/2标示重复，保留原始sample列供核对；`Bud_21/Bud_22`、`Seed_31/Seed_32`同样分别表示两份重复。上面的CellBender比较脚本目前仍使用附件中的器官合计参照，没有自动读取这两张新表。

在CellBender版Step13、Step14全部完成后运行，读取已有汇总表和对象。它不会重新QC、去双胞、标准化或聚类，也不会改动输入文件。

## 输入与运行

```bash
Rscript /public/home/liuzhongpeng/rice_singlecell_atlas/rice_analysis_2026/cellbender_pipeline/scripts/Step14D_Compare_author_cell_counts_CellBender_v5.R
```

输入：

- `results/analysis_2026/step13_QC_DoubletFinder_cellbender/all_samples_doublet_summary.csv`：22个样本的各阶段数量。
- `results/analysis_2026/step14_merge_replicates_cellbender/all_tissues_resolution_candidates.rds`：11个组织/时期的实际合并对象。
- `results/cellranger_arc/<样本>/outs/filtered_feature_bc_matrix/barcodes.tsv.gz`：CellBender前的Cell Ranger filtered条形码数，兼容未压缩的barcodes.tsv。此文件缺失时，该阶段记NA，其他阶段继续。

无需重新读取22份表达矩阵，也无需重新下载作者obj。作者数量直接使用你本次提供的附件：Culm/ST=19740、Flag_Leaf/Flag=4394、Leaf/leaf=13771、Root/Root=31108、SAM/SAM=13791、Tiller_Bud/Bud=8858、SP/SP=17457、Spikelet/Seed=6276。

这些是每个器官合并重复的总数，因此本轮各阶段也先对同器官Rep1、Rep2求和。附件未提供Spikelet_s3、Spikelet_s4、Spikelet_s6的作者数量，仍输出这三组自己的阶段统计，作者数量和比较差值保留NA，不能写成0。

## 比较哪些阶段

1. `ARC_filtered`：Cell Ranger ARC判定含细胞的filtered条形码数。raw矩阵含大量空液滴，不把raw条形码总数当作细胞数。
2. `CellBender_filtered`：Step13读取的CellBender filtered RNA输入条形码数，对应汇总表`Cells_input`。
3. `Created`：CreateSeuratObject之后的细胞数，对应`Cells_created`；现有脚本建对象时要求至少200个基因。
4. `After_MAD`：Step13.2宽松基因范围和MAD都完成后的细胞数，对应`Cells_after_MAD`。现有汇总表没有单独记录宽松范围过滤之后、MAD之前的数量，不能伪造一个中间阶段。
5. `After_QC`：追加基因数≥500且UMI≥1000之后的数量，对应`Total`。这是运行DoubletFinder之前的总数。
6. `Singlets`：去除Doublet后保留的细胞数，对应`Singlet`。
7. `Step14`：从实际Step14对象统计的细胞数。降维和候选聚类本身不再删除细胞，通常与同器官Step13 Singlets之和相同。

Step13中的SCTransform、PCA、临时聚类、UMAP、pK评估和双胞分类不会进一步删除细胞，不重复列出多个相同数量的阶段；真正去双胞发生在保留Singlet时。

## 输出和查看顺序

结果目录：`results/analysis_2026/step14D_author_cell_counts_cellbender/`。

- `Step14_final_vs_author.csv`：优先查看，每个组织一行，列出作者总数、当前Step14总数、差值、百分比和数量提示。
- `cell_counts_all_stages.csv`：每个组织一行，将7个阶段数量横向排列，还包含最终差值和合并数量核对。
- `all_stages_vs_author.csv`：每个组织、每个阶段一行，共11×7=77行，每一阶段都计算与作者的差值。
- `cell_counts_by_replicate.csv`：22个样本的原始统计，并补充ARC_filtered、Step14和合并差值。
- `author_cells_reference.csv`：附件中的8个作者参照。
- `all_stages_cell_counts.pdf`：11组阶段数量变化，红色虚线表示作者最终数量；三个额外时期没有作者虚线。
- `all_stages_vs_author_percent.pdf`：有作者参照的8个器官各阶段的差异百分比。
- `Step14_final_vs_author.pdf`：最终细胞数并排比较，下方显示最终相差百分比。
- `Step14D_cell_counts_report.pdf`：四页总报告，依次为阶段数量表、阶段数量变化、阶段差异百分比和最终比较。
- `比较说明.txt`、`sessionInfo.txt`：解释和实际运行环境。

PDF使用英文标签，避免服务器默认字体缺少中文字形；CSV的数量提示和README使用中文。PDF表格的`n/a`对应CSV中的NA，表示没有数量记录或作者参照。

## 如何判断“差别大不大”

计算公式是：

```text
difference_cells   = 我的数量 - 作者数量
difference_percent = 100 × (我的数量 - 作者数量) / 作者数量
ratio_to_author    = 我的数量 / 作者数量
```

正差值代表比作者多，负差值代表比作者少。默认`DIFF_THRESHOLD <- 10`：绝对相差百分比不超过10%，提示“相差不超过10%”；超过10%则提示比作者多或少。可以调整这个查看参考，它不是作者规定，也不是统计显著性或质量合格线。

作者参照是最终公开对象的数量，不是作者每个中间阶段的数量。早期阶段与它相差较多可能只是后续仍需过滤，判断本轮最终数量是否接近，优先看Step14行。即使最终相差很小，也不能证明筛掉了同一批细胞或完全复现作者。

`change_from_previous`是本轮相邻阶段“当前数量减去上一阶段数量”：负数为数量减少，正数为数量增加。CellBender会重新判断哪些条形码含细胞，ARC_filtered到CellBender_filtered可能增加，不应把这段增加直接判为脚本错误。

`merge_difference = Step14 - Singlets`用于核对Step14与Step13。同一轮结果应为0；不为0时脚本发出警告，保留差值供检查，常见原因是混用了不同轮次的文件或另行筛选了细胞。

不要为了接近作者数量而反向调节QC或双胞参数。输入数据、细胞判断、RNA/ATAC质控、过滤规则和最终细胞组成都可能影响数量，仍需结合QC、重复一致性和marker证据判断。

## 验证范围

完成R语法检查；用22个模拟样本验证了重复求和、77行阶段比较、百分比分母、10%边界、缺少参照保留NA、缺少一个重复的ARC记录不误当0，以及Step14与Singlet不一致的警告。使用模拟数据生成并检查PDF排版。未读取服务器真实结果，所以当前没有本轮实际差值结论。
