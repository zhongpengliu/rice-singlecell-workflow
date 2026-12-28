# 25 · 从 Seurat 准备单细胞 RNA 计数矩阵

[模块首页](../README.md) · [处理脚本](../scripts/25_prepare_expression.R) · [只读复检](../scripts/check_expression.R) · [模拟输入脚本](../../05_tests/expression/make_example.R)

**已有结果时先看[独立复检](#独立复检)。** [小型示例](#小型示例)和真实对象都需要下方四份参考表。只有源码时，建议先做[第 52 步独立练习](../../05_tests/validation/README.md)。所有命令都从项目根目录执行，每次只运行一条。正式数据请在计算节点处理。

## 输入要求

安装[第 06 步 R 环境](../../00_environment/06_r.md)，使用仓库的 `pixi.toml` 和 `pixi.lock`。本步调用 R、SeuratObject、Matrix、data.table，读取含 SCT 的对象时还会加载 Seurat。已安装环境及输入齐备后可离线运行。

**主要输入**为按器官命名的 Seurat 对象列表，保存为一个 RDS。每个元素对应一个器官，可以含多个样本。用自己的单个 Seurat 对象时，在 R 中把它放进命名列表，例如 `list(Root = obj)`，再保存到一个新的 RDS 文件。请使用真实器官名。

| 项目 | 要求 |
|---|---|
| RNA 计数 | 每个对象有且仅有一个 `RNA` 的 `counts` 层，基因 × 细胞，内存中的 `dgCMatrix`，有限、非负、整数。总计数为零的细胞会触发停止 |
| 基因 | 所有器官的原始行名与行序相同。允许使用本版 MSU7 的部分基因。行名不能重复 |
| 细胞 | 对象列名、RNA 计数列名和元数据行名顺序一致，完整细胞名在整个列表中唯一 |
| 必填元数据 | `sample` 为样本或重复的唯一名称，`cell_type` 为上游标签。不能缺失或为空。原有的 unknown 标签原样保留 |
| 可选元数据 | `replicate`、`barcode`、`author_cell_id`、`author_sample`。整列不存在时记作 `.`。提供的字段不能含缺失值、空值、制表符或换行 |
| 上游核对 | 若有 `analysis_group`，必须与器官名一致。若有 `nCount_RNA`、`nFeature_RNA`，必须与 RNA counts 一致 |
| PCA | 有 `pca` 时直接保留其全部细胞坐标，必须与细胞顺序相同且数值有限。无 PCA 也能准备计数 |

**参考输入**来自第 16、17 和 24 步。GitHub 源码包不含运行结果。请按原步骤生成，或在新副本中按下列相对路径放入同一版本的四份文件。这里的数量只约束本版参考表，不限制用户提供的细胞数。

| 项目根目录下的文件 | 本版内容 |
|---|---|
| `02_database/gene_annotation/genes.tsv` | [第 16 步](../../02_database/docs/16_msu7_annotation.md)的 55,986 个 MSU7 基因 |
| `02_database/tf_mapping/planttfdb_tfs.txt` | [第 17 步](../../02_database/docs/17_tf_ids.md)的 1,862 个 PlantTFDB 候选 TF |
| `02_database/database_validation/annotated_tfs.txt` | [第 24 步](../../02_database/docs/24_database_validation.md)主表的 771 个 TF |
| `02_database/database_validation/experimental_tfs.txt` | 第 24 步有实验来源的 28 个 TF |

## 小型示例

这三条命令分别生成模拟输入、提取计数、独立复检。示例同样需要上面的四份参考表。v4.0.0 发布页的模拟结果包只对应第 52 步，不包含这四份表。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 05_tests/expression/make_example.R
```

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/25_prepare_expression.R 05_tests/results/expression/example.rds example
```

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/check_expression.R 05_tests/results/expression/example.rds example
```

示例由两个模拟器官组成，条形码跨器官重复，但完整细胞名不同。预期为 5 个基因 × 6 个细胞、22 个 UMI，含 1 个零表达基因、1 个未匹配基因，未提供 PCA。结果在 `03_expression/single_cell/example/`。已有 `05_tests/results/expression/example.rds` 时跳过第一条。已有示例结果时只运行第三条。

## 准备真实数据

示例假定把自己的 RDS 放在 `03_expression/inputs/annotated_list.rds`。该目录由使用者自行准备，已在 Git 中忽略。也可以直接传入已有文件的路径，不必复制大型对象。

本批次使用上游按器官合并并完成 SCT 的八器官 `annotated_list.rds`。旧仓库可参考[用作者选择的细胞和注释读取 ARC raw](https://github.com/zhongpengliu/rice-singlecell-workflow/blob/56eba3399b9c6b4e1361850fddf1a2059ebba04a/03_author_annotation_rerun/scripts/Step13_Read_ARC_raw_with_author_annotations.R)及[按器官合并并计算 SCT 与 PCA](https://github.com/zhongpengliu/rice-singlecell-workflow/blob/56eba3399b9c6b4e1361850fddf1a2059ebba04a/03_author_annotation_rerun/scripts/Step14_Merge_replicates_SCT_author_annotations_v5.R)。旧脚本含原机路径，不能在新机器上直接照搬。作者对象提供保留细胞和标签，UMI 来自上游自行处理的 Cell Ranger ARC raw RNA 计数。没有直接使用作者对象的计数，也没有重跑上游质控。MSU7 只指参考注释。样本品种单独按来源核对。

**本批次的样本范围**　[GSE232863 官方样本表（SOFT，gzip）](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE232nnn/GSE232863/soft/GSE232863_family.soft.gz)中，按器官名和重复号匹配的 16 个 RNA 样本均标注 `genotype: Nipponbare`。本批次包含 Culm、Flag_Leaf、Leaf、Root、SAM、Tiller_Bud、SP 和 Spikelet 各两份，未加入额外的 Spikelet s3、s4、s6。不同器官的标注日龄从 2 天到 120 天不等，跨器官的差异可能同时反映取样时间。[研究论文](https://www.nature.com/articles/s41586-025-09251-0)和 GEO 中的其他文库不自动计入本次分析。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/25_prepare_expression.R 03_expression/inputs/annotated_list.rds rice
```

第一个参数为输入路径，第二个是运行名 `rice`。换服务器时只需把两条命令中的输入路径换成自己的同结构 RDS，路径含空格请加引号。运行名以字母或数字开头，只含字母、数字、下划线或短横线。新结果保存在 `03_expression/single_cell/运行名/`。同名目录或链接已存在时停止，不自动覆盖。

1. 明确读取 [RNA assay 的 counts 层](https://satijalab.github.io/seurat-object/reference/Layers.html)。原对象的默认 assay 是 SCT，不能用默认 assay 代替 RNA。
2. 按器官在列表中的顺序合并稀疏矩阵列。保留全部基因和细胞。没有归一化、插补、合并重复、构建 metacell 或生成网络。
3. [SeuratObject 的编号处理](https://github.com/satijalab/seurat-object/blob/v5.4.0/R/utils.R#L874-L885)会把特征名中的下划线改成短横线。仅对严格匹配 `LOC-Os数字两位g数字五位` 且能在参考表找到对应项的编号恢复下划线，例如 `LOC-Os05g41070` 对应 `LOC_Os05g41070`。其他字符保持原样。不盲目去掉转录本后缀，也不猜测 RAP 编号。
4. 同一标准编号对应多行或全表零匹配会停止。个别未匹配行保留原名并标注 `unmatched`。所有输出写齐后，才使用 GNU `mv -nT` 整体发布。失败时只清理本次未完成的临时目录。

## 独立复检

使用**同一原始输入和同一运行名**。这条命令只读，不调用生成脚本。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/check_expression.R 03_expression/inputs/annotated_list.rds rice
```

复检从 MSU7 表反向构造可能的别名，核对 TF 标记。重新读取原始 RNA 计数，按器官比较稀疏列的边界、每个非零位置和计数，检查细胞名、样本、细胞类型、可选字段和原有 PCA，再重算逐细胞、逐基因和分样本统计。显式存储的零会在比较前去除，不改变矩阵数值。通过后末行显示 `PASS  25`。

## 提交到 Slurm

下面是两条独立的提交示例。先检查第一条作业退出码为 0 和输出文件，再提交第二条。已有结果只需第二条。按服务器要求设置分区、账户及 Pixi 路径。资源申请为示例，不代表实际用量。

```bash
sbatch --ntasks=1 --cpus-per-task=4 --mem=64G --time=01:00:00 --output=03_expression/25_process_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/25_prepare_expression.R 03_expression/inputs/annotated_list.rds rice'
```

```bash
sbatch --ntasks=1 --cpus-per-task=4 --mem=64G --time=01:00:00 --output=03_expression/25_check_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/check_expression.R 03_expression/inputs/annotated_list.rds rice'
```

日志位于 `03_expression/25_任务名_作业号.out`。本次输入 RDS 约 4.72 GB，加载后的对象更大。处理和复检均在计算节点完成，示例每项申请 4 核、64 GB、1 小时。

## 读取结果

先打开 `sample_summary.tsv` 确认各样本的细胞数。再看 `genes.tsv` 中的编号和 TF 检出情况。TSV 第一行为列名，RDS 用 R 的 `readRDS()` 读取。

| 文件 | 内容和使用方法 |
|---|---|
| `counts.rds` | 稀疏 `dgCMatrix`。行名为 `gene_id`，列名为 `cell_id`，数值为原始 RNA UMI。保持稀疏形式，不要直接转成稠密矩阵 |
| `cells.tsv` | 与列顺序一致。`cell_id` 唯一。保留器官 `organ`、样本 `sample`、上游标签 `cell_type` 和四列可选信息。`total_umi` 为每细胞计数之和，`n_genes` 为每细胞检出的基因数 |
| `genes.tsv` | 与行顺序一致。`source_id` 为输入行名。`id_status` 取 `exact`（原名命中）、`restored`（恢复下划线后命中）或 `unmatched`（未命中）。`planttfdb`、`annotated_tf`、`experimental_tf` 用 1 和 0 表示是否在对应名单。`n_cells` 为至少检出 1 个 UMI 的细胞数，`total_umi` 为该基因的总计数 |
| `sample_summary.tsv` | 按 `organ` 和 `sample` 汇总细胞数、不同标签数、总 UMI 和非零项数。`nonzero` 统计有计数的基因与细胞组合，每个组合只计一次 |
| `pca_by_organ.rds` | 可选。按器官命名的原始 PCA 坐标列表，行为细胞，列为主成分。只包含原先有 PCA 的器官。本批次为各器官独立的 SCT PCA，每个器官 50 列，不能跨器官直接计算距离 |

在项目根目录用 `pixi run --locked --no-install --offline -e r R --vanilla` 打开 R。以下代码核对行列名，统计各器官的细胞数，列出在矩阵中但没有检出的主表 TF。查看示例时将 `rice` 改为 `example`。

```r
suppressPackageStartupMessages(library(Matrix))
folder <- "03_expression/single_cell/rice"
counts <- readRDS(file.path(folder, "counts.rds"))
cells <- read.delim(file.path(folder, "cells.tsv"), quote = "", colClasses = "character", na.strings = NULL)
genes <- read.delim(file.path(folder, "genes.tsv"), quote = "", colClasses = "character", na.strings = NULL)
stopifnot(identical(colnames(counts), cells$cell_id),
          identical(rownames(counts), genes$gene_id))
print(dim(counts))
print(table(cells$organ))
print(genes$gene_id[genes$annotated_tf == "1" & genes$n_cells == "0"])
```

### 本次八器官结果

这组数字只用于核对本批次。**检出**指所有细胞中至少出现 1 个 UMI，不能据此推断 TF 调控活性。

| 指标 | 实测值 |
|---|---:|
| 器官、样本、细胞 | 8、16、115,395 |
| 总 UMI、非零项 | 349,662,500、175,622,502 |
| 基因行数 | 55,986 |
| 恢复下划线、原名匹配、未匹配 | 55,801、185、0 |
| 至少检出一次、始终为零 | 46,156、9,830 |
| 检出的 PlantTFDB 候选 TF | 1,799 / 1,862 |
| 检出的主表 TF | 767 / 771 |
| 检出的实验来源 TF | 28 / 28 |

未检出的主表 TF 为 `LOC_Os04g46670`、`LOC_Os11g01130`、`LOC_Os12g01120` 和 `LOC_Os12g37415`，仍保留在矩阵中。保留 `SP-unknown` 的 813 个细胞和 `Seed-unknown` 的 1,133 个细胞，没有重新分群或注释。

除脚本内的复检外，本批次还比对了上游合并前 16 个样本的 RNA 计数、保留细胞的注释表、器官汇总和第 23 步正式排名库的基因名。**排名库与表达矩阵的基因集合相同，排列顺序不同。** 使用 `gene_id` 关联。115,395 个细胞只有 107,297 个不同的裸条形码，跨样本请用 `cell_id` 关联。

本批次中，作者合并对象的条形码后缀和单样本 ARC 后缀经常不同。回溯时先按样本分组。仅当两边在该样本内各有一个固定后缀、16 位序列在各自一侧均唯一时，才可用样本名和序列做核对。仍需检查完整 `author_cell_id` 和注释。本步只读上游已有匹配，不会改写细胞编号。

## 常见问题

- **只有源码，找不到真实输入。** 仓库不含上游单细胞 RDS。先用示例包熟悉输入格式，再提供自己的对象。不同样本的检出数可以不同。
- **提示缺少单一 counts 层。** 在 R 中检查 `SeuratObject::Layers(obj[["RNA"]], search = NA)`。若只有 `counts.1`、`counts.2` 等分层，先在输入副本中确认各层来源、合并计数并核对行列名。不要把 `data`、`scale.data` 或 SCT 的计数改名顶替。
- **编号或行顺序报错。** 检查参考版本、转录本编号和重复映射。基因集合完全相同时才可在上游副本中重新排序。不要按行号直接拼接或自行补零。
- **运行名已存在。** 先独立复检。确需重跑，请换新名字，如 `rice_v2`，复检时也用新名字。复检失败不会修改结果。
- **没有 PCA 文件。** 所有输入都没有 `pca` 时属于预期情况。第 25 步不会重算 PCA。

本步结束于原始稀疏计数和元数据的准备与复检。确认各器官都有至少 20 个主成分并通过本步复检后，可单独执行[第 26 步 metacell 构建](26_metacells.md)。两个步骤都不运行 pySCENIC。后续具备候选网络和对应表达矩阵后，请使用[正式 ctx 入口和独立复检](../../04_network/docs/ctx.md#用自己的数据)。该入口采用[第 24 步的行序修正](../../02_database/docs/24_database_validation.md#原版与修正模式)，不直接读入本步的 RDS。
