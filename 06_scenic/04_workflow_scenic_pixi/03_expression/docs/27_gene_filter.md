# 27 · metacell 表达基因过滤

[表达模块](../README.md) · [处理脚本](../scripts/27_filter_genes.R) · [独立复检](../scripts/check_gene_filter.R) · [小型示例](#小型示例)

本步根据检出频率和正式 cisTarget 排名库的基因范围筛选表达矩阵的行。保留所有 metacell 列和通过筛选的原始 UMI，另存每个基因的去留依据。**已有 `03_expression/gene_filter/rice/` 时，直接执行[独立复检](#独立复检)。**

在 Linux x86_64 上进入含 `pixi.toml` 和 `pixi.lock` 的项目根目录，使用[第 06 步的 R 环境](../../00_environment/06_r.md#安装-r-环境)。脚本用到 Matrix、data.table 和 arrow。本步无需安装新的包或读取 Seurat 对象。

## 输入和命令参数

两个脚本使用相同的四个参数，顺序如下。

| 顺序 | 本批次参数 | 读取或写入的内容 |
| --- | --- | --- |
| 1 | `03_expression/metacells/rice` | [第 26 步](26_metacells.md#读取结果)的 `counts.rds` 和 `metacells.tsv`，矩阵列名与表中 `metacell_id` 一一同序 |
| 2 | `03_expression/single_cell/rice/genes.tsv` | 同批[第 25 步基因表](25_single_cell.md#读取结果)。`gene_id` 与矩阵行名同序，`source_id` 追溯原始编号。带有 TF 标记和各基因的原始总 UMI |
| 3 | `02_database/cistarget_filtered/MSU7_TSS_up2000_down500.variable.genes_vs_motifs.rankings.feather` | [第 23 步](../../02_database/docs/23_cistarget.md)生成、[第 24 步](../../02_database/docs/24_database_validation.md)验收的正式排名库。匹配实际基因列名，排除 `motifs` 列 |
| 4 | `rice` | 输出运行名。结果放在 `03_expression/gene_filter/rice/` |

先确认第 25、26 步的复检通过。前两个路径可以使用不同的运行名，但必须来自同一批数据。脚本核对输入行列、每个基因和每列的 UMI、每列检出基因数。正式排名库的基因顺序无需与表达矩阵一致。仅在编号完全匹配时视为入库，不在本步修改编号。

## 正式过滤

在计算节点运行一次。如果要保留另一份结果，把两条命令最后的 `rice` 都改成新名字，如 `rice_v2`，不要改动输入目录。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/27_filter_genes.R 03_expression/metacells/rice 03_expression/single_cell/rice/genes.tsv 02_database/cistarget_filtered/MSU7_TSS_up2000_down500.variable.genes_vs_motifs.rankings.feather rice
```

成功后先看 `gene_filter.tsv` 的 `reason` 和 `keep`，再检查 `metacells.tsv` 的 `total_umi_kept` 与 `frac_umi_kept`。脚本先写入专用临时目录，四个文件全部生成后才移入结果目录。遇到同名目录、文件或链接会停止。

## 独立复检

另行运行下面的命令。复检不调用处理脚本，不修改输入或结果，也不依赖旧版结果。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/check_gene_filter.R 03_expression/metacells/rice 03_expression/single_cell/rice/genes.tsv 02_database/cistarget_filtered/MSU7_TSS_up2000_down500.variable.genes_vs_motifs.rankings.feather rice
```

复检根据原始稀疏矩阵的非零位置重新统计每个基因的全局检出数，用矩阵乘法重建各组的检出数。通过整数比较重做筛选，核对全部基因、分组、列统计和顺序。最后逐列核对原矩阵中应保留的行号和原始 UMI，能发现行列总和不变的错位。比例按表中的六位小数精度复查，去留判定和原始计数精确比较。

本批次通过后末行如下。使用自己的数据时数字会改变。

```text
PASS  27  genes 27980  metacells 3522  groups 56  global 27901  extra 79  UMI 349537486
```

## 提交到 Slurm

下列方式与直接运行二选一。申请量按本次服务器示例填写，按需补充本地账户和分区。确保计算节点能找到 `pixi`。

1. 先单独提交过滤作业。已有结果时跳过。

```bash
sbatch --ntasks=1 --cpus-per-task=4 --mem=16G --time=00:40:00 --output=03_expression/27_build_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/27_filter_genes.R 03_expression/metacells/rice 03_expression/single_cell/rice/genes.tsv 02_database/cistarget_filtered/MSU7_TSS_up2000_down500.variable.genes_vs_motifs.rankings.feather rice'
```

2. 确认构建日志和退出状态正常后，另行提交复检。

```bash
sbatch --ntasks=1 --cpus-per-task=4 --mem=16G --time=00:40:00 --output=03_expression/27_check_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/check_gene_filter.R 03_expression/metacells/rice 03_expression/single_cell/rice/genes.tsv 02_database/cistarget_filtered/MSU7_TSS_up2000_down500.variable.genes_vs_motifs.rankings.feather rice'
```

## 小型示例

[示例脚本](../../05_tests/expression/make_gene_filter_example.R)生成 11 个基因、300 个 metacell 和一个模拟 Feather 文件。无需真实数据。它专门包含临界值和未入库基因。生成、过滤、复检分别执行。

1. 生成模拟输入。已有 `05_tests/results/expression/filter_input/` 时跳过。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 05_tests/expression/make_gene_filter_example.R
```

2. 过滤示例。已有 `03_expression/gene_filter/example/` 时跳过。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/27_filter_genes.R 05_tests/results/expression/filter_input 05_tests/results/expression/filter_input/genes.tsv 05_tests/results/expression/filter_input/test.genes_vs_motifs.rankings.feather example
```

3. 复检示例。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/check_gene_filter.R 05_tests/results/expression/filter_input 05_tests/results/expression/filter_input/genes.tsv 05_tests/results/expression/filter_input/test.genes_vs_motifs.rankings.feather example
```

预期保留 `g01`、`g02`、`g03`、`g06`、`g10`，共 5 行 × 300 列、320 个 UMI。可以在 `gene_filter.tsv` 重点检查以下几行。

| 基因 | 观察 | 决定 |
| --- | --- | --- |
| g02 | 在 300 列中检出 3 次，正好 1% | 全局通过 |
| g03 | 全局检出 2 次，在 Root 的 A 类中检出 2/4 | 组内补入 |
| g04 | Root 的 B 类只有两列，两列均检出 | 组太小且全局未达标，剔除 |
| g06 | 在 3 列的 unknown 组检出 2 次 | 组内补入 |
| g07 | 所有列均检出，但不在排名库中 | 剔除 |
| g11 | 在一列中有 100 个 UMI | 只算一次检出，剔除 |

## 筛选规则

保留[旧版表达流程的 D5 规则](https://github.com/zhongpengliu/rice-singlecell-workflow/blob/main/06_scenic/01_reference_db_and_metacells_v2_stepbystep/scripts/03_expression/01_build_metacells.R#L145-L166)。一个基因在某列的原始 UMI 大于零，就记为该列检出一次。计数为 1 和 100 都只算一次。每列权重相同。

**入库且满足下列任一条件就保留。**

| 规则 | 判定 | 本批次示例 |
| --- | --- | --- |
| 全局 | 检出列数 ≥ 全部列数的 1% | 3,522 列中至少检出 36 列 |
| 组内 | 在任意一个至少有 3 列的组中，检出列数 ≥ 该组列数的 50% | 7 列的组至少检出 4 列，4 列的组至少检出 2 列 |

第 26 步按器官、细胞类型和样本分别聚类，得到 112 个分组。第 27 步只为统计检出率，按 **器官 × 细胞类型** 合并计算不同样本的列，共 56 组。矩阵列和细胞归属保持不变。unknown 类别继续单独参与统计。小于 3 列的组仍计入全局分母。没有合格组时只用全局规则。

保留原有 TF 标记供核对。TF 与其他基因使用同一检出标准。任何表达基因只要符合条件均可保留。第 27 步不生成网络推断用的最终 TF 名单。

## 读取结果

正式目录为 `03_expression/gene_filter/rice/`。

| 文件 | 内容 |
| --- | --- |
| `counts.rds` | 过滤后的 `dgCMatrix`。行是通过的基因，列是全部 metacell，保持原有相对顺序，仍为原始 UMI |
| `gene_filter.tsv` | 每个输入基因一行。包括两个基因编号、是否入库、检出数和比例、最高组、两条筛选标记、最终决定、原因和三个 TF 标记 |
| `metacells.tsv` | 每列的原分组标签和细胞数。后缀 `_all` 是过滤前的 UMI 和检出基因数，`_kept` 是过滤后统计。`frac_umi_kept` 为保留 UMI 占比 |
| `group_summary.tsv` | 每组一行。`eligible` 表示组内规则是否适用。`n_passing` 是在本组通过组内规则且已入库的基因数，`n_extra` 为其中未达到全局门槛的数量 |

单独查看 `keep` 能确定是否保留。要追踪原因，查看下表。

| `reason` | 含义 | 本批次基因数 |
| --- | --- | ---: |
| `both` | 通过全局和组内两条规则 | 23,333 |
| `global_only` | 只通过全局规则 | 4,568 |
| `group_only` | 只通过组内规则 | 79 |
| `below_cutoffs` | 有检出，但两个门槛都未达到 | 18,176 |
| `undetected` | 没有检出 | 9,830 |
| `outside_rankings` | 未入库，优先标记此原因 | 0 |

`pass_global` 和 `pass_group` 记录表达条件，`in_rankings` 单列记录库内匹配。比例列在判断后才舍入到六位小数。`best_group` 记录合格组中检出率最高的一组。无合格组或合格组均未检出时为 `NA`。多个组并列最高时，沿用旧版 R `table()` 的排序，记录第一个。不同系统的字符排序设置可能影响并列组的展示，去留判断不受影响。

在项目根目录打开 R，可用以下代码核对保留行和列，并查看组内补入的基因。

```r
library(Matrix)
path <- "03_expression/gene_filter/rice"
x <- readRDS(file.path(path, "counts.rds"))
genes <- read.delim(file.path(path, "gene_filter.tsv"), colClasses = "character", quote = "", na.strings = NULL)
meta <- read.delim(file.path(path, "metacells.tsv"), colClasses = "character", quote = "", na.strings = NULL)
stopifnot(identical(rownames(x), genes$gene_id[genes$keep == "TRUE"]),
          identical(colnames(x), meta$metacell_id))
table(genes$reason)
head(genes[genes$reason == "group_only", c("gene_id", "best_group", "max_frac_in_group")])
summary(as.numeric(meta$frac_umi_kept))
```

## 本批次结果

- 55,986 个基因全部匹配排名库。全局保留 27,901 个，组内补入 79 个不同基因，合计 27,980 个。各组 `n_extra` 相加得到 92 次命中，含重复基因。以基因表的 `group_only` 统计去重数。
- 保留 3,522 列，UMI 从 349,662,500 降到 349,537,486，总保留率约 99.9642%，无空列。单列保留率中位数约 99.97%，最低约 96.26%。
- PlantTFDB 标记保留 1,495 / 1,862，主表 TF 保留 735 / 771，实验来源 TF 保留 28 / 28。三类有交集，不能相加。表达检出不能证明 TF 活性或靶向关系。

## 常见问题

- **排名库编号不匹配。** 核查版本、矩阵方向和 `gene_id`。不要将 `source_id`、转录本编号或基因行号直接替代标准基因编号。
- **读到的矩阵维度不对。** 第 25 步的列是单细胞，第 26 步的列是 metacell，第 27 步只过滤第 26 步的基因行。要复检时仍需第 26 步完整矩阵。
- **没有基因通过或出现空列。** 无基因通过会停止。个别列过滤后为零时会警告并保留该列，先查输入和对应样本。复检通过表示计算符合规则，不表示样本质量一定合格。
- **运行名已存在。** 使用同一批输入直接复检，确需重跑时更换运行名。不要删除原有目录再试。

**本步结束于基因过滤。** 复检通过后，可单独运行[第 28 步 metacell 表达矩阵归一化](28_normalization.md)。请保留第 26、27 步的原始计数和列信息，以及本步 `gene_filter.tsv`。归一化分母使用过滤前的 `total_umi_all`。过滤后矩阵的列和是 `total_umi_kept`，不可用来替换分母。
