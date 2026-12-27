# 28 · metacell 表达矩阵归一化

[表达模块](../README.md) · [处理脚本](../scripts/28_normalize_metacells.R) · [独立复检](../scripts/check_normalization.R) · [小型示例](#小型示例)

本步把第 27 步保留的原始 UMI 转成 **log1p(CP10K)**。用第 26 步全部基因的总 UMI 校正每个 metacell 的文库大小。保留基因、列顺序和非零位置不变。新结果保存为稀疏 RDS 和逐列统计表。

**已有 `03_expression/normalized/rice/` 时，只做[独立复检](#独立复检)。** 初次使用可从下方的手算示例开始。

## 运行前准备

在 Linux x86_64 服务器进入含 `pixi.toml`、`pixi.lock` 的项目根目录。使用[第 06 步 R 环境](../../00_environment/06_r.md#安装-r-环境)中的 Matrix 和 data.table。处理脚本使用 GNU `mv -nT` 在写完两份结果后将目录整体移到目标路径，避免覆盖同名结果。macOS 自带的 `mv` 缺少 `-T`，请在 Linux 上运行处理脚本。

两个脚本使用相同的三个参数。前两个目录中有同名文件，请保留各自的目录结构。

| 顺序 | 参数示例 | 使用的文件与用途 |
| --- | --- | --- |
| 1 | `03_expression/metacells/rice` | [第 26 步](26_metacells.md#读取结果)的 `counts.rds` 和 `metacells.tsv`。从全部基因计数重算每列的分母 |
| 2 | `03_expression/gene_filter/rice` | [第 27 步](27_gene_filter.md#读取结果)的 `counts.rds`、`gene_filter.tsv`、`metacells.tsv`。读取保留基因、原始 UMI 和过滤前后统计 |
| 3 | `rice` | 输出运行名。此例写到 `03_expression/normalized/rice/` |

第 26、27 步须来自同一批次并分别通过复检。脚本核对全部基因编号、保留行、列名和顺序、分组标签、原始计数和每列汇总。不需要原始 Seurat 对象、PCA、排名库或旧版 Loom 文件。

## 归一化公式

沿用[原流程的 D4 方法](https://github.com/zhongpengliu/rice-singlecell-workflow/blob/main/06_scenic/01_reference_db_and_metacells_v2_stepbystep/scripts/03_expression/01_build_metacells.R#L168-L177)。对每个 metacell 单独计算。以下 `x` 表示一个保留基因的原始 UMI。

```text
total_umi_all = 过滤前该列所有基因的 UMI 之和
cp10k_factor  = 10000 / total_umi_all
CP10K         = x × cp10k_factor
表达值         = ln(1 + CP10K)
```

先固定全基因分母，随后只缩放保留的行。这与原版先归一化整张矩阵再选择保留行等价。使用自然对数，原始零仍为零。脚本只处理稀疏非零项，不把整张矩阵展开成稠密矩阵。

**为什么列和会低于 10,000？** 全部基因的 CP10K 之和为 10,000。第 27 步过滤掉了一部分计数，因此保留行在取对数前的列和为 `10000 × total_umi_kept / total_umi_all`。这个值记录在 `cp10k_sum`。取完对数后，列和没有固定目标。请勿再把保留行重新缩放到 10,000。

## 正式归一化

在计算节点运行一次。若另跑一份，只需同步更改处理和复检命令最后的运行名，例如 `rice_v2`。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/28_normalize_metacells.R 03_expression/metacells/rice 03_expression/gene_filter/rice rice
```

完成后查看 `normalization.tsv` 中的分母、缩放倍数和取对数前的列和。结果目录已存在时停止，脚本不会自动复检或进入后续步骤。

## 独立复检

另行运行下面的命令。复检只读上述五个原始输入和两份新结果，不加载处理脚本。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/check_normalization.R 03_expression/metacells/rice 03_expression/gene_filter/rice rice
```

复检从第 26 步稀疏矩阵逐列提取原始 UMI，重算分母，核对第 27 步保留的行和计数。随后按 `log1p(10000 × x / total_umi_all)` 逐项重算，再按 `expm1(表达值) × total_umi_all / 10000` 反推 UMI。检查行列名、稀疏列边界和非零行号，可发现多出的非零项或丢失的计数。

表达值的绝对误差上限为 `1e-12`，反推 UMI 为 `1e-8`。统计表中的倍数按 `1e-12 × max(1, 预期倍数)` 核对，`cp10k_sum` 允许 `1e-7` 的绝对误差，用于容纳浮点累加和保存时的舍入。原始计数、基因和列编号精确匹配。

本批次通过后末行如下。其他数据的数字可能不同。

```text
PASS  28  genes 27980  metacells 3522  nonzero 40615885  zero_columns 0
```

## 提交到 Slurm

使用 Slurm 时，以下两条替代上面的直接运行命令。本批次每个作业申请 4 个 CPU、16 GB 内存和 40 分钟。依照集群要求补充账户和分区，确保计算节点可以找到 `pixi`。

1. 首次提交处理。已有结果时跳过。

```bash
sbatch --ntasks=1 --cpus-per-task=4 --mem=16G --time=00:40:00 --output=03_expression/28_build_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/28_normalize_metacells.R 03_expression/metacells/rice 03_expression/gene_filter/rice rice'
```

2. 检查日志和作业退出状态，成功后再提交复检。

```bash
sbatch --ntasks=1 --cpus-per-task=4 --mem=16G --time=00:40:00 --output=03_expression/28_check_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/check_normalization.R 03_expression/metacells/rice 03_expression/gene_filter/rice rice'
```

## 小型示例

[示例生成脚本](../../05_tests/expression/make_normalization_example.R)只生成本步需要的五份模拟输入。原始矩阵有 4 个基因 × 4 列，剔除 1 个基因后保留 3 行。每条命令独立运行。

1. 生成模拟输入。若已有 `05_tests/results/expression/normalization_input/`，跳过本条。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 05_tests/expression/make_normalization_example.R
```

2. 归一化。若已有 `03_expression/normalized/example/`，跳过本条。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/28_normalize_metacells.R 05_tests/results/expression/normalization_input/metacells 05_tests/results/expression/normalization_input/gene_filter example
```

3. 独立复检。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/check_normalization.R 05_tests/results/expression/normalization_input/metacells 05_tests/results/expression/normalization_input/gene_filter example
```

预期为 3 个基因 × 4 列、7 个非零值。用下表核对 `normalization.tsv` 和表达矩阵。

| 列 | 全部 UMI | 保留 UMI | 缩放倍数 | 保留行 CP10K 列和 | gA 原始 UMI | gA 最终表达值 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| MC1 | 10 | 3 | 1,000 | 3,000 | 1 | 6.908755 |
| MC2 | 20 | 10 | 500 | 5,000 | 2 | 6.908755 |
| MC3 | 6 | 6 | 1,666.666667 | 10,000 | 0 | 0 |
| MC4 | 4 | 1 | 2,500 | 2,500 | 0 | 0 |

以 MC1 为例，gA 占过滤前总量的 1/10，归一化得到 `log1p(1000)`。MC2 中 gA 的原始 UMI 有 2 个，但也占 2/20，所以表达值相同。若错误地用过滤后的 3 和 10 作分母，前两列的 gA 表达值就会不同。

## 读取结果

| 输出文件 | 内容 |
| --- | --- |
| `log1p_cp10k.rds` | `dgCMatrix` 稀疏表达矩阵。行为第 27 步保留的基因，列为 metacell。行列名和顺序不变 |
| `normalization.tsv` | 每列一个记录。含 `metacell_id`、器官、细胞类型、样本、重复、成员数、过滤前后 UMI、保留行中的检出基因数 `n_genes_kept`、缩放倍数和取对数前的 CP10K 列和 |

在项目根目录打开 R。查看正式结果时可运行以下代码。查看示例时把 `rice` 改成 `example`。

```r
library(Matrix)
path <- "03_expression/normalized/rice"
x <- readRDS(file.path(path, "log1p_cp10k.rds"))
info <- read.delim(file.path(path, "normalization.tsv"), colClasses = "character",
                   na.strings = NULL, quote = "")
stopifnot(identical(colnames(x), info$metacell_id))
dim(x)
length(x@x)
summary(as.numeric(info$cp10k_sum))
x[1:3, 1:4, drop = FALSE]
```

## 本批次结果

- 矩阵为 27,980 行 × 3,522 列，非零值 40,615,885 个，过滤后全零列 0 个。
- 归一化分母来自过滤前的 55,986 个基因。每列总 UMI 为 13,724–745,765，合计 349,662,500。过滤后保留 349,537,486 个原始 UMI。
- `cp10k_factor` 范围约 0.013409–0.728651。`cp10k_sum` 的最小值、中位数、最大值分别约为 9,626.35、9,996.80 和 9,999.76。归一化矩阵中非零表达值约为 0.013320–8.736863。

## 常见问题

- **分母为零。** 过滤前总 UMI 必须为正。若原始总量为正、仅保留行全零，会警告并保留该列。复检末行的 `zero_columns` 会给出数量。
- **行列或计数不匹配。** 先核对运行名和输入批次，确保第 26 步目录排在第 27 步目录之前。两个目录里都有原始计数文件。不要按文件名互换，也不要用归一化矩阵替换原始输入。
- **运行名已存在。** 使用原输入直接复检。确需重跑请换新运行名，不要清除旧目录。
- **能否再次归一化？** 此处的表达值已完成一次缩放和一次自然对数变换。需要原始计数时请回到第 26 或 27 步，避免对本步输出重复取对数。

本步到归一化和独立复检结束。没有导出 Loom，也没有执行网络推断、ctx 或 AUCell。
