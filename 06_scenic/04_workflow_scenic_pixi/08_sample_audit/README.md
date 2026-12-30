# 08_sample_audit · 日本晴单细胞样本核查

[项目首页](../README.md) · [环境安装](../QUICKSTART.md) · [作业资源](../RESOURCES.md) · [第 57 步命令](docs/57_commands.md)

本模块追踪 [GSE232863](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE232863) 八个器官的细胞来源，复核样本设计对调控子活性和特异性排名的影响。要核对旗叶差额，先从第 57 步的 `flag_leaf/rice/trace.tsv` 入手。要解释第 38 步模型的重复项，请读第 58 步。

| 步骤 | 核心问题 | 首先查看 | 操作 |
|---|---|---|---|
| 57 | 论文、作者对象、ARC 和实际入组之间的细胞数在哪一层发生变化 | `sources/rice/organs.tsv` 和 `flag_leaf/rice/trace.tsv` | [来源与计数](docs/57_commands.md) |
| [58](step58/README.md) | 重复标签和唯一生物样本 ID 会怎样影响方差估计 | `step58/review/rice/variance.tsv` | [四种模型与数值复检](step58/docs/58_commands.md) |
| [59](step59/README.md) | 两份重复的组成、权重或样本范围变化后，哪些排名仍然保留 | `step59/review/rice/by_group.tsv` | [按重复和条件核对](step59/docs/59_commands.md) |
| [60](step60/README.md) | 如何把来源、方差和排名按同一口径汇总 | `step60/report/rice/sample_audit.pdf` 或同名 HTML | [绘图、汇编及验图](step60/docs/60_commands.md) |

**适用范围**　这些脚本按本批图谱的样本、标签、公开论文版式和验收数字编写。仓库提供代码、命令和[器官对应表](tables/organ_map.tsv)。原始矩阵、RDS、上游注释、正式结果表、图片、日志及成品报告需在本地准备或生成。仅有源码或第 52 步的模拟数据时，无法直接复现本模块。换数据集须重新审查分组、计数断言、模型和图中文字。

## 交给候选分析

完成 57–60 步后保留同一批次的源表，尤其是 `step60/cross/rice/regulons.tsv`。与[07 模块](../07_validation/README.md)的结合表汇合后，按[候选模块清单](../09_candidate_prioritization/v2/docs/inputs.md)核对输入。08 模块固定的上游 `rice` 路径与 09 内部的可选运行名分别管理。

## 怎样开始

1. 获取[含 08 模块的源码](../QUICKSTART.md#找到项目)，在 Linux x86_64 安装并测试四套 Pixi 环境。下文所有命令均从含 `pixi.toml` 的工作流根目录执行。可在根目录用 `umask 077` 限制新结果的访问权限。
2. 按下表准备原件和已有 SCENIC 结果。第 57 步使用第 25、26、38 步的结果。完整核查另需第 33、35、39 步的表格。已具备这些输入时，可直接开始。无需第 45–51 步的 DAP-seq 结果或第 56 步的旧版归档。
3. 依次执行 57A–D，逐项复检。确认通过后再分别运行第 58、59、60 步。每条命令只做一项任务，选择处理或复检时看清脚本名。复检中使用 Python 断言，请勿启用 `-O`。
4. **首次完整运行统一用 `rice`**。相邻步骤从上游固定的 `rice/` 读取。只重做某一步时可更换该步运行名，处理与复检须一致，后续步骤不会自动改读新名字。完整重做请另建独立副本。输出目录已存在时保留原目录并检查现有结果。

## 准备第 57 步输入

以下“上游”均指 SCENIC 之前的图谱项目根目录。本例使用 `08_sample_audit/inputs/atlas`。也可把命令中该参数换成实际目录，不必重复复制大矩阵。上游 `step13` 和 `step14D` 是前处理项目的编号，与本工作流的第 13、14 步无关。

| 位置 | 必需文件 |
|---|---|
| 本模块根目录 | `tables/organ_map.tsv` 的器官对应和图 1b 公开计数，`inputs/GSE232863_family.soft.gz` 的 GEO 样本记录 |
| 上游根目录 | `SraRunTable.csv` 和 `raw_data/metadata/ENA_RunTable.tsv` |
| 上游作者对象 | 处理从 `zuozhe/GSE232863_scRNA_omics.Rds` 读取，独立复检从 `raw_data/GSE232863_scRNA_omics.Rds` 读取。两处应指向内容一致的原件，这两份路径不代表生物学重复 |
| 上游论文材料 | `table/2024-03-04957E-s3/Supplementary_Table_1.xlsx` 与 `table/41586_2025_9251_MOESM3_ESM.zip`。分别用于处理和复检 |
| 上游注释 | `results/analysis_2026/step13_author_cells_arc_raw/` 下的 `author_cell_annotations.csv`、`retained_cell_annotations.csv`，以及 `results/analysis_2026/step14D_author_reference/author_cells_by_sample.csv` |
| 上游旗叶矩阵 | `results/cellranger_arc/Flag_Leaf_Rep1/outs/` 和 `Flag_Leaf_Rep2/outs/` 下各自的 `raw_feature_bc_matrix.h5`、`filtered_feature_bc_matrix.h5` 及对应的 Matrix Market 目录和 gzip 文本 |
| 正式项目 | `03_expression/inputs/annotated_list.rds`、`03_expression/single_cell/rice/`、`03_expression/metacells/rice/` 以及 `06_downstream/variance/rice/variance.tsv` |

[论文](https://www.nature.com/articles/s41586-025-09251-0)和补充材料中的名称与作者对象不全一致。`SP` 对应 SP8，`Spikelet` 对应作者的 Seed。请核对样本表和原件版本。`SraRunTable.csv` 和 ENA 表须保留各自的原始列名。缺少作者对象、ARC 文件或上游注释时，SOFT 文件无法补齐这些输入。

### 上游文件从哪里来

同一仓库的早期流程保留了生成输入的脚本。以下链接固定在原 v4.0.0 对应的提交。旧脚本中的路径和集群设置只作来源参考，使用前先核对本机路径、软件版本及样本名。

- [Cell Ranger ARC 计数](https://github.com/zhongpengliu/rice-singlecell-workflow/blob/375161837d90b405ebd56fd987b251433bae8d1c/01_shared_preprocessing/server_original/10_cellranger_arc_all.slurm)生成各文库的 `results/cellranger_arc/样本名/outs/`。
- [上游 Step 13](https://github.com/zhongpengliu/rice-singlecell-workflow/blob/375161837d90b405ebd56fd987b251433bae8d1c/03_author_annotation_rerun/scripts/Step13_Read_ARC_raw_with_author_annotations.R)导出 `author_cell_annotations.csv` 和 `retained_cell_annotations.csv`。前者对应作者注释，后者用于复核本地保留的细胞。
- [上游 Step 14D](https://github.com/zhongpengliu/rice-singlecell-workflow/blob/375161837d90b405ebd56fd987b251433bae8d1c/03_author_annotation_rerun/scripts/Step14D_Extract_author_cell_counts_by_replicate.R)按重复汇总作者的细胞数，生成 `author_cells_by_sample.csv`。

### 可选下载 GEO 样本记录

仅在本地没有该文件时运行。已有同版 SOFT 文件时按上表放置即可。下载失败请先检查原文件，避免覆盖。

```bash
mkdir -p 08_sample_audit/inputs
```

```bash
(
  set -eC
  curl -fsSL https://ftp.ncbi.nlm.nih.gov/geo/series/GSE232nnn/GSE232863/soft/GSE232863_family.soft.gz > 08_sample_audit/inputs/GSE232863_family.soft.gz
  gzip -t 08_sample_audit/inputs/GSE232863_family.soft.gz
)
```

## 第 57 步输出与读法

| 阶段 | 输出目录，均相对 `08_sample_audit/` | 表和行数 | 看什么 |
|---|---|---|---|
| 57A | `author/rice/` | `samples.tsv` 16 行，`layers.tsv` 15 行 | 作者 RNA 计数、注释和保留名单。`absent` 和 `extra` 均应为 0 |
| 57B | `sources/rice/` | `libraries.tsv` 44 行，`samples.tsv` 16 行，`organs.tsv` 8 行 | 运行号、样本对应、论文与 RDS 差额。`extra_stage` 是另列的发育时期 |
| 57C | `coverage/rice/` | `flow.tsv` 16 行，`replicates.tsv` 56 行，`design.tsv` 1 行 | 各样本细胞去向、重复覆盖及统计限制 |
| 57D | `flag_leaf/rice/` | `trace.tsv` 2 行，`cross_match.tsv` 4 行 | Rep1 和 Rep2 分别追溯。`assigned` 为原配对，`swapped` 为交叉对照 |

`author_RNA_UMI` 来自作者公开对象。`arc_UMI` 来自本地 ARC 原始 RNA 计数。`step26` 是纳入的单细胞数，`metacells` 是聚合后的单元数。`raw_only` 统计作者名单中能在本地 raw 矩阵找到、在 filtered 矩阵找不到的条码。

`paper_minus_author` 为论文计数减去作者对象计数，`lost_after_author` 为作者对象计数减去第 26 步纳入的细胞数。分别看两列才能定位差额发生在哪个阶段。交换文库后短条码也可能匹配，需要同时核对 UMI 和检出基因数。差额本身不能证明具体筛选原因。

## 提交到集群

[逐项命令](docs/57_commands.md)可在已分配的计算节点执行。若使用 Slurm，可在项目根目录把其中一条命令作为 `--wrap` 参数提交。例如，完成 57A 后单独提交 57B，登录时先确认 `pixi` 在计算节点的 PATH 中，分区、账号和资源按本地要求调整。

```bash
sbatch --ntasks=1 --cpus-per-task=1 --mem=4G --time=00:10:00 --wrap='pixi run --locked --no-install --offline -e base python -I -B 08_sample_audit/scripts/57b_sources.py 08_sample_audit/inputs/atlas rice'
```

调度器返回作业号时只是提交成功。检查退出码、任务输出和对应的独立复检后再继续。57A 的处理和复检分别申请过 80G 和 90G 内存，不宜在登录节点直接运行。
