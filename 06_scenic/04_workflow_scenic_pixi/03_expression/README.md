# 03_expression · 水稻单细胞和 metacell 表达矩阵

[项目首页](../README.md) · [步骤依赖](../WORKFLOW.md#步骤依赖) · [25 单细胞](docs/25_single_cell.md) · [26 构建 metacell](docs/26_metacells.md) · [27 表达基因过滤](docs/27_gene_filter.md) · [28 归一化](docs/28_normalization.md) · [29 导出 Loom](docs/29_loom.md)

| 步骤 | 输入 | 输出 | 独立复检 |
| --- | --- | --- | --- |
| [25](scripts/25_prepare_expression.R) | Seurat 对象列表和参考表 | 原始 RNA 计数、注释、样本汇总及已有的 PCA | [check_expression.R](scripts/check_expression.R) |
| [26](scripts/26_build_metacells.R) | 第 25 步计数、两张注释表和分器官 PCA | 聚合计数、成员归属、每列统计和分组汇总 | [check_metacells.R](scripts/check_metacells.R) |
| [27](scripts/27_filter_genes.R) | 第 26 步原始计数和列信息、第 25 步基因表、正式排名库 | 筛选后原始计数、基因去留、每列和分组统计 | [check_gene_filter.R](scripts/check_gene_filter.R) |
| [28](scripts/28_normalize_metacells.R) | 同批次第 26、27 步的计数、列信息和基因去留表 | log1p(CP10K) 表达矩阵和逐列统计 | [check_normalization.R](scripts/check_normalization.R) |
| [29](scripts/29_export_loom.R) | 第 28 步矩阵和统计表 | 基因 × metacell 的 Loom | [逐值复检](scripts/check_loom.R) · [pySCENIC 读回](scripts/check_loom_reader.py) |

每次只运行一个脚本。第 29 步另需 [pySCENIC](../00_environment/05_pyscenic.md) 读回。五步都使用[第 06 步的 R 环境](../00_environment/06_r.md)，在含 `pixi.toml` 和 `pixi.lock` 的项目根目录执行。

## 25 · 单细胞表达矩阵准备

开始前先核对[第 16、17、24 步的四份参考表](docs/25_single_cell.md#输入要求)。第 25 步的模拟练习也会读取它们。没有参考表时可先用[第 52 步示例](../05_tests/validation/README.md)检查验证流程。

第 25 步从按器官命名的 Seurat 列表提取 **RNA 原始计数**。每行一个基因，每列一个细胞。保留原细胞顺序、原始基因名、重复、作者注释和已有的分器官 PCA 坐标。代码不去除零表达基因，不按 TF 名单裁剪，也不执行归一化或 metacell 聚合。

准备[四份参考表](docs/25_single_cell.md#输入要求)。首次试用可先跑[六个模拟细胞](docs/25_single_cell.md#小型示例)。

**已有 `03_expression/single_cell/rice/` 时，只执行复检。** 复检会重读原始 RDS，建议使用计算节点。以下示例使用自备的 `03_expression/inputs/annotated_list.rds`，该目录不会随 Git 分发。实际文件可放在其他位置，处理和复检需传入同一路径和运行名。

1. 首次生成。完成后查看 `sample_summary.tsv`。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/25_prepare_expression.R 03_expression/inputs/annotated_list.rds rice
```

2. 在原输入上[单独复检](docs/25_single_cell.md#独立复检)。核对最后的 `PASS  25`。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/check_expression.R 03_expression/inputs/annotated_list.rds rice
```

## 26 · 单细胞 metacell 构建

[第 26 步说明](docs/26_metacells.md)包含[带 PCA 的模拟示例](docs/26_metacells.md#小型示例)、聚类规则和 [Slurm 命令](docs/26_metacells.md#提交到-slurm)。本步在同一器官、细胞类型和样本内聚类，按基因合计原始 RNA UMI。需要第 25 步各器官的 PCA。

1. [构建 metacell](scripts/26_build_metacells.R)。已有 `03_expression/metacells/rice/` 时跳过本条。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/26_build_metacells.R 03_expression/single_cell/rice rice
```

2. [独立复检](scripts/check_metacells.R)。确认末行显示 `PASS  26`。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/check_metacells.R 03_expression/single_cell/rice rice
```

本批次将 115,395 个细胞分为 3,522 个 metacell，保留 55,986 个基因和 349,662,500 个 UMI。先查看 [`group_summary.tsv` 和 `metacells.tsv`](docs/26_metacells.md#读取结果)。

## 27 · metacell 表达基因过滤

[第 27 步说明](docs/27_gene_filter.md)包含[筛选规则](docs/27_gene_filter.md#筛选规则)、[模拟示例](docs/27_gene_filter.md#小型示例)和 [Slurm 命令](docs/27_gene_filter.md#提交到-slurm)。本步需要第 26 步的原始矩阵和 metacell 表、第 25 步基因表及正式 cisTarget 排名库。

1. [按检出率过滤基因](scripts/27_filter_genes.R)。已有 `03_expression/gene_filter/rice/` 时跳过本条。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/27_filter_genes.R 03_expression/metacells/rice 03_expression/single_cell/rice/genes.tsv 02_database/cistarget_filtered/MSU7_TSS_up2000_down500.variable.genes_vs_motifs.rankings.feather rice
```

2. 对同一批输入[独立复检](scripts/check_gene_filter.R)。确认末行显示 `PASS  27`。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/check_gene_filter.R 03_expression/metacells/rice 03_expression/single_cell/rice/genes.tsv 02_database/cistarget_filtered/MSU7_TSS_up2000_down500.variable.genes_vs_motifs.rankings.feather rice
```

本批次保留 27,980 个基因、3,522 个 metacell 和 349,537,486 个 UMI。可先看 [`gene_filter.tsv` 中的去留原因和 `metacells.tsv` 中过滤前后的 UMI](docs/27_gene_filter.md#读取结果)。本步输出仍为原始计数。

## 28 · metacell 表达矩阵归一化

[第 28 步说明](docs/28_normalization.md)包含[计算公式](docs/28_normalization.md#归一化公式)、[四列手算示例](docs/28_normalization.md#小型示例)和 [Slurm 命令](docs/28_normalization.md#提交到-slurm)。使用同一批第 26、27 步的结果。保留第 27 步的基因行，用第 26 步全部基因的每列总 UMI 作分母。

1. [生成 log1p(CP10K) 表达矩阵](scripts/28_normalize_metacells.R)。已有 `03_expression/normalized/rice/` 时跳过本条。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/28_normalize_metacells.R 03_expression/metacells/rice 03_expression/gene_filter/rice rice
```

2. [独立复检](scripts/check_normalization.R)。确认末行显示 `PASS  28`。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/check_normalization.R 03_expression/metacells/rice 03_expression/gene_filter/rice rice
```

本批次输出 27,980 个基因 × 3,522 个 metacell 的稀疏表达矩阵。参见 [`log1p_cp10k.rds` 和 `normalization.tsv` 的读取方法](docs/28_normalization.md#读取结果)。归一化不改变原始计数文件。

## 29 · 导出 pySCENIC 所需的 Loom

按[第 29 步](docs/29_loom.md)先导出，再用 R 逐值复检并用 pySCENIC 读回。已有 `03_expression/loom/rice/` 时跳过导出。正式结果交给[第 30 步](../04_network/docs/30_tfs.md)。也可先用[小矩阵测试](../05_tests/README.md#验证-loom)。

## 输出位置

```text
03_expression/
├── README.md
├── docs/
│   ├── 25_single_cell.md
│   ├── 26_metacells.md
│   ├── 27_gene_filter.md
│   ├── 28_normalization.md
│   └── 29_loom.md
├── scripts/
│   ├── 25_prepare_expression.R
│   ├── check_expression.R
│   ├── 26_build_metacells.R
│   ├── check_metacells.R
│   ├── 27_filter_genes.R
│   ├── check_gene_filter.R
│   ├── 28_normalize_metacells.R
│   ├── check_normalization.R
│   ├── 29_export_loom.R
│   ├── check_loom.R
│   └── check_loom_reader.py
├── single_cell/
│   └── rice/
│       ├── counts.rds           稀疏 RNA UMI 矩阵，基因 × 细胞
│       ├── cells.tsv            顺序与矩阵列完全一致
│       ├── genes.tsv            顺序与矩阵行完全一致
│       ├── sample_summary.tsv   每个器官、样本一行
│       └── pca_by_organ.rds     仅在输入含 PCA 时生成
├── metacells/
│   └── rice/
│       ├── counts.rds           稀疏 RNA UMI 矩阵，基因 × metacell
│       ├── cell_to_metacell.tsv 每个原始细胞一行
│       ├── metacells.tsv        每个 metacell 一行，与矩阵列顺序相同
│       └── group_summary.tsv    每个器官、细胞类型和样本组合一行
├── gene_filter/
│   └── rice/
│       ├── counts.rds           过滤后的原始 UMI，基因 × metacell
│       ├── gene_filter.tsv      每个输入基因的去留依据和 TF 标记
│       ├── metacells.tsv        每列过滤前后的 UMI 和检出基因数
│       └── group_summary.tsv    每个器官和细胞类型的组内命中统计
├── normalized/
│   └── rice/
│       ├── log1p_cp10k.rds      已归一化的稀疏矩阵，基因 × metacell
│       └── normalization.tsv    每列的分母、保留 UMI、缩放倍数和 CP10K 列和
└── loom/
    └── rice/
        └── expression.loom     已归一化的基因 × metacell 矩阵
```

第 25 步实测保留 55,986 个基因、115,395 个细胞和 349,662,500 个 UMI。共有 767 个主表 TF 和 28 个实验来源 TF 至少检出一次。其他输入的细胞数和检出数可以不同。

表达矩阵与正式排名库按 `gene_id` 匹配，不能依赖行号。原始条形码会跨样本重复，按 `cell_id` 连接细胞数据。各器官的 PCA 坐标独立，不能直接比较不同器官的主成分距离。

[单细胞表字段](docs/25_single_cell.md#读取结果) · [Slurm 示例](docs/25_single_cell.md#提交到-slurm) · [常见问题](docs/25_single_cell.md#常见问题)

[metacell 表字段](docs/26_metacells.md#读取结果) · [为什么与旧版数量不同](docs/26_metacells.md#本批次结果) · [常见问题](docs/26_metacells.md#常见问题)

[过滤结果字段](docs/27_gene_filter.md#读取结果) · [第 27 步实测统计](docs/27_gene_filter.md#本批次结果) · [常见问题](docs/27_gene_filter.md#常见问题)

[归一化结果读取](docs/28_normalization.md#读取结果) · [第 28 步实测统计](docs/28_normalization.md#本批次结果) · [常见问题](docs/28_normalization.md#常见问题)

三份 `counts.rds` 都是原始 UMI。第 25 步的列是单细胞，第 26–29 步的列是相同的 metacell。第 27–29 步的基因行相同。第 28 步的 `log1p_cp10k.rds` 已按全部基因的 UMI 总量归一化并取自然对数。第 29 步原值导出，pySCENIC 读回的维度为 metacell × 基因。
