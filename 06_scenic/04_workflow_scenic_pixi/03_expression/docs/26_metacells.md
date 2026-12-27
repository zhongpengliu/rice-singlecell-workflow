# 26 · 构建单细胞 metacell

[表达模块](../README.md) · [第 25 步](25_single_cell.md) · [构建脚本](../scripts/26_build_metacells.R) · [独立复检](../scripts/check_metacells.R)

一个 metacell 是同一器官、细胞类型和样本内一组细胞的合计表达。用已有 PCA 判断哪些细胞相近，用 RNA 原始 UMI 计算表达。每个细胞恰好进入一个 metacell。

**已有 `03_expression/metacells/rice/` 时，直接做[独立复检](#独立复检)。** 初次试用可运行[小型示例](#小型示例)。在 Linux x86_64 的项目根目录运行，使用已安装的[第 06 步 R 环境](../../00_environment/06_r.md)。不需要额外安装 metacell 软件。

## 输入要求

先确认[第 25 步复检](25_single_cell.md#独立复检)通过。从该次输出的同一个目录读取下列四个文件。正式示例目录是 `03_expression/single_cell/rice/`。

| 文件 | 需要的内容 |
| --- | --- |
| `counts.rds` | 基因 × 细胞的原始 RNA UMI 稀疏矩阵，R 类型为 `dgCMatrix`。行列与下列两表同序，显式零已在第 25 步移除 |
| `genes.tsv` | 唯一的 `gene_id`、`n_cells`、`total_umi`。保留第 25 步的基因编号和全部行，包括零表达行 |
| `cells.tsv` | 唯一的 `cell_id`、`organ`、`cell_type`、`sample`、`replicate`、`total_umi`、`n_genes` |
| `pca_by_organ.rds` | 按器官命名的矩阵列表。每个器官至少 20 列，以前 20 列为准。行名和顺序须与该器官的细胞一致 |

第 25 步允许没有 PCA，第 26 步要求所有器官都有 PCA。不同器官可以使用独立的坐标系。每个器官内的各样本须使用与此次输入匹配的坐标。不能把另一版对象的 PCA 直接换进来。脚本不会重新拟合 PCA，也不会调用 Seurat 重聚类或更新细胞类型。

## 正式构建

在计算节点运行。两个参数依次为**输入目录**和**输出运行名**。输出目录自动定为 `03_expression/metacells/运行名/`。如需另跑一份，将两条命令末尾的 `rice` 一起改为新名称，例如 `rice_v2`，保留输入路径。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/26_build_metacells.R 03_expression/single_cell/rice rice
```

完成后先看 `group_summary.tsv` 中的分组数、细胞数和小簇处理次数，再看 `metacells.tsv` 的大小分布。脚本在临时目录写齐四份文件后整体移入结果目录。已有同名目录、文件或链接时停止。

## 独立复检

另行运行下列命令。脚本只读原始输入和本次结果，不读取历史结果，也不调用构建脚本。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/check_metacells.R 03_expression/single_cell/rice rice
```

复检从原始细胞表重建分组，用相同的 R k-means 参数复现初始簇。随后直接计算各细胞到其他中心的距离，独立核对小簇分配、编号和每个细胞的归属。最后逐列对原始计数求和，核对每个基因和全部统计字段。任一处不一致都会报错退出。

本批数据通过时末行应包含以下内容。其他输入的数值会不同。

```text
PASS  26  cells 115395  groups 112  metacells 3522  genes 55986  UMI 349662500  size 10 30 140
```

## 提交到 Slurm

若使用 Slurm，以下两条替代上面的直接运行命令。按本机要求补充账户、分区和队列，确保计算节点可找到 `pixi`。示例资源是本批数据的申请值。两个作业分别提交，切勿同时向同一运行名构建和复检。

1. 先提交构建。已有结果时跳过。

```bash
sbatch --ntasks=1 --cpus-per-task=4 --mem=32G --time=01:00:00 --output=03_expression/26_build_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/26_build_metacells.R 03_expression/single_cell/rice rice'
```

2. 检查第一份作业日志并确认成功，再单独提交复检。

```bash
sbatch --ntasks=1 --cpus-per-task=4 --mem=32G --time=01:00:00 --output=03_expression/26_check_%j.out --wrap='pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/check_metacells.R 03_expression/single_cell/rice rice'
```

## 小型示例

第 25 步的六细胞示例不带 PCA。这里使用[单独的模拟输入脚本](../../05_tests/expression/make_metacell_example.R)，直接生成上述四个文件。只需要准备好 R 环境，无需下载水稻参考数据。

1. 生成输入。若 `05_tests/results/expression/metacell_input/` 已存在，跳过本条。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 05_tests/expression/make_metacell_example.R
```

2. 构建示例。若 `03_expression/metacells/example/` 已存在，跳过本条。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/26_build_metacells.R 05_tests/results/expression/metacell_input example
```

3. 独立复检。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/check_metacells.R 05_tests/results/expression/metacell_input example
```

预期 185 个细胞分为 4 组，生成 8 个基因 × 6 个 metacell 的矩阵，共 2,399 个 UMI。最小组为 6 个 `unknown` 细胞，单独保留。查看成员表，`cell_089` 应与 `cell_001` 同属一个 metacell，`cell_090` 则与 `cell_045` 同属另一个。最后一个基因保持全零。

## 细胞如何分组

本步沿用[原流程的聚类与小簇处理](https://github.com/zhongpengliu/rice-singlecell-workflow/blob/main/06_scenic/01_reference_db_and_metacells_v2_stepbystep/scripts/03_expression/01_build_metacells.R)，将构建与后续表达处理分开。

1. 按 `organ × cell_type × sample` 分组，保留每组的原始细胞顺序。这里的样本是 `Root_Rep1` 之类的完整名称。原流程把这一列写作 `replicate`。本版另保留原始 `replicate`（如 `Rep1`），缺少时为 `.`。同一器官下一个样本只能对应一个重复标签。请先确认 `sample` 能区分所有实际样本。
2. 取该器官 PCA 的第 1–20 列。初始簇数为 `max(1, round(n / 30))`，采用 R 的舍入规则。目标大小为 30，并非每簇都要有 30 个细胞。若只有一簇，直接保留整组。
3. 其余各组在聚类前分别执行 `set.seed(42)`。调用 `stats::kmeans`，使用 `Hartigan-Wong`、`nstart = 10`、`iter.max = 100`。
4. 若有小于 10 个细胞的簇，每轮先解散最小簇，按其余簇的当前成员计算中心。逐个细胞按平方欧氏距离分配给最近的中心，同一小簇的细胞可以分开。大小或距离相同时优先原编号较小的簇。每轮重新检查，直到全部达标或只剩一簇。整个分组不足 10 个细胞时保留一簇并标记 `below_min`。
5. 组内按细胞数降序编号，相同大小按原编号排列。用稀疏的细胞归属矩阵汇总全部原始计数。保留含 `unknown` 的原始标签，不与其他标签合并。

## 读取结果

正式运行产物在 `03_expression/metacells/rice/`。用 `metacell_id`、`cell_id` 和 `gene_id` 连接数据，不依赖跨文件的行号，也不要靠拆分编号猜标签。

| 文件 | 每项代表什么 |
| --- | --- |
| `counts.rds` | 基因 × metacell 的稀疏 UMI 总数。基因行与输入 `genes.tsv` 一致，列与 `metacells.tsv` 一致 |
| `cell_to_metacell.tsv` | 每个原细胞一行。给出 `cell_id`、器官、细胞类型、样本、重复标签和所属 `metacell_id` |
| `metacells.tsv` | 每个 metacell 一行。含分组标签、是否含 unknown、`n_cells`、`below_min`、`total_umi` 和检出基因数 `n_genes` |
| `group_summary.tsv` | 每个分组一行。含细胞数、UMI、初始簇数 `k_initial`、最终数 `n_metacells`、解散的小簇数 `small_merged`（按簇计数） |

在 R 中查看每个器官的 metacell 数和大小分布。

```r
library(Matrix)
path <- "03_expression/metacells/rice"
m <- readRDS(file.path(path, "counts.rds"))
info <- read.delim(file.path(path, "metacells.tsv"), colClasses = "character", na.strings = NULL, quote = "")
stopifnot(identical(colnames(m), info$metacell_id))
dim(m)
table(info$organ)
summary(as.integer(info$n_cells))
```

## 本批次结果

| 指标 | 实测 |
| --- | ---: |
| 器官 / 样本 / 分组 | 8 / 16 / 112 |
| 分配细胞数 / 输入细胞数 | 115,395 / 115,395 |
| 初始簇 / 解散小簇 / 最终 metacell | 3,849 / 327 / 3,522 |
| 每个 metacell 的最小 / 中位 / 最大细胞数 | 10 / 30 / 140 |
| 含 unknown 标签的细胞 / metacell | 1,946 / 57 |
| 基因 / 非零计数位置 / UMI 总数 | 55,986 / 40,726,331 / 349,662,500 |

**为什么旧版是 3,520 个？** 对两批存档逐器官核对，原始 RNA 计数和用于分组的细胞标签相同，前 20 个主成分的坐标存在差异。固定原聚类代码、参数和细胞顺序，分别使用两批 PCA 可复现 3,520 和 3,522 个 metacell。当前第 25 步使用后者，与同一上游对象生成的历史结果逐细胞、逐基因一致。比较基因名时用 `genes.tsv` 的 `source_id` 对应原始行名。不同版本的同名 metacell 可能包含不同细胞，不要混用成员表和矩阵。

**如何解读？** 每列是多个细胞的 UMI 总和，细胞多的列可能有更大的文库。metacell 数量不能当作独立生物学重复数。本步不做表达基因筛选、归一化、Loom 导出或网络分析。

复检通过后，可单独执行[第 27 步表达基因过滤](27_gene_filter.md)。请保留这一版完整的 `counts.rds` 和 `metacells.tsv`。后续归一化需要过滤前的每列总 UMI。

## 常见问题

- **缺少 PCA 或次序不同。** 返回第 25 步核查对象、器官名和细胞顺序。不要补零、借用其他器官的主成分或拼接不同批次文件。
- **聚类报错或警告。** 检查各组的有效主成分和不同坐标数量，查看 Slurm 日志。遇到不收敛警告时先确认原因，不能把两次运行相符当作已收敛的证明。
- **结果已存在。** 复检使用生成结果时的同一输入目录和运行名。需要重新构建时换新运行名。脚本不会覆盖或删除历史结果。
- **复检提示归属不符。** 先核对输入和结果是否配套、PCA 是否同一版本、细胞顺序是否一致，再确认使用仓库锁定的 R 环境。复检只定位差异，不会自动改写文件。
