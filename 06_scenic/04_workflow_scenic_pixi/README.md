# 水稻 SCENIC 分析流程 · Pixi 版

在 Linux x86_64 服务器上，从软件安装开始，构建日本晴 MSU7 启动子 cisTarget 库，用自己的 Seurat 对象生成 metacell 表达矩阵，推断候选网络并分析调控子活性。每个处理脚本只做当前步骤，处理和复检分别运行。默认运行名用 `rice` 举例。

| 你现在有什么 | 从哪里开始 |
| --- | --- |
| 只有源码 | 先按下方 01–07 准备环境，保留配套的 `pixi.toml` 和 `pixi.lock` |
| 想先练习，不下载水稻原件 | [小矩阵、模拟 GRN 和 AUCell 下游示例](05_tests/README.md) |
| 需要从头建库 | [08、11、15 的 11 组原件](01_reference/README.md#正式建库所需的原件) → [16–24 建库与验收](02_database/README.md)。DAP-seq 附件可按需下载 |
| 有已注释的 Seurat 对象和本版数据库 | [25–29 整理表达矩阵](03_expression/README.md) → [30–34 网络与活性](04_network/README.md) |
| 想检查预测靶基因或比较器官与细胞类型 | [35–44 下游分析](06_downstream/README.md) · [指标和适用范围](06_downstream/README.md#读表与解释) |

[本版复测范围](05_tests/README.md#本版复测范围)列出了实际运行过的步骤、验证办法和限制。

**仓库不含原始数据、Seurat 对象或预建正式数据库。** 第 25 步需要[按器官命名的 Seurat 对象列表](03_expression/docs/25_single_cell.md#输入要求)。继续构建 metacell 需要分器官 PCA。第 38 步需要有意义的重复编号。新数据的数量和结果会不同。

## 从这里开始

使用 GitHub 分支时，可在新位置下载整个仓库，再进入其中的 Pixi 版子目录。已取得独立源码包时直接进入含 `pixi.toml` 和 `pixi.lock` 的目录即可。

```bash
git clone --depth 1 --branch scenic-v3-pixi https://github.com/zhongpengliu/rice-singlecell-workflow.git rice-scenic-pixi
cd rice-scenic-pixi/06_scenic/04_workflow_scenic_pixi
```

以下文档中的项目根目录和仓库根目录均指这个含 `pixi.toml` 的目录。完整路径不能含空格、其他空白字符或冒号，以免 R 软件库无法加载。安装 Pixi 后按[日常使用说明](00_environment/README.md#验证与日常使用)让当前终端和计算节点能找到 `pixi`。已有环境可直接看[管理和复测](00_environment/07_management.md)。

如果只想准备参考数据，完成 **01–03** 后即可进入[参考数据模块](01_reference/README.md)。要配置全部环境时，继续按表格顺序执行。每次运行一条命令，确认输出后再选择下一步。

| 步骤与说明 | 在项目根目录执行 | 检查结果 |
| --- | --- | --- |
| [01 · 安装 Pixi](00_environment/README.md) | `bash 00_environment/01_install_pixi.sh` | 查看 Pixi 路径及版本，已测试 0.82.0 |
| [02 · 核对项目](00_environment/02_init_pixi.md) | `bash 00_environment/02_init_pixi.sh` | 已有清单时只读，应能看到 `workflow_scenic` 和 `linux-64` |
| [03 · 安装 base](00_environment/03_base.md) | `bash 00_environment/03_install_base.sh` | 显示 10 个直接依赖并完成安装。已有环境时跳到下一行 |
| [03 · 测试 base](00_environment/03_base.md#测试) | `bash 00_environment/03_test_base.sh` | 末行显示 `PASS`，两条模拟序列共 12 bp |
| [04 · 安装 database](00_environment/04_database.md#安装环境) | `bash 00_environment/04_install_database.sh` | 列出 12 个直接依赖并完成安装 |
| [04 · 安装建库工具](00_environment/04_database.md#安装建库工具) | `bash 00_environment/04_install_database_tools.sh` | 显示 cbust 提交号 5911cd6，工具安装到 `tools/database/` |
| [04 · 测试 database](00_environment/04_database.md#测试) | `bash 00_environment/04_test_database.sh` | 末行显示 `PASS`，2 个 motif × 4 个模拟基因 |
| [05 · 安装 pySCENIC](00_environment/05_pyscenic.md#安装) | `bash 00_environment/05_install_pyscenic.sh` | 列出 19 个直接依赖并完成安装 |
| [05 · GRN 测试](00_environment/05_pyscenic.md#测试-grn) | `bash 00_environment/05_test_pyscenic.sh grn` | `PASS`，178 条模拟候选关系 |
| [05 · ctx 测试](00_environment/05_pyscenic.md#测试-ctx) | `bash 00_environment/05_test_pyscenic.sh ctx` | `PASS`，2 组 TF 与 motif 配对 |
| [05 · AUCell 测试](00_environment/05_pyscenic.md#测试-aucell) | `bash 00_environment/05_test_pyscenic.sh aucell` | `PASS`，60 个模拟细胞 × 2 个调控子 |
| [06 · 安装 R](00_environment/06_r.md#安装-r-环境) | `bash 00_environment/06_install_r.sh` | 显示 R 4.5.3，环境名为 `r` |
| [06 · 安装 SCopeLoomR](00_environment/06_r.md#安装-scopeloomr) | `bash 00_environment/06_install_scopeloomr.sh` | SCopeLoomR 0.13.0 安装到 `tools/r/library/` |
| [06 · 测试 R](00_environment/06_r.md#测试-r) | `bash 00_environment/06_test_r.sh` | `PASS`，120 个模拟基因 × 48 个细胞，5 个主成分 |
| [07 · 检查四个环境](00_environment/07_management.md#检查安装状态) | `bash 00_environment/07_status.sh` | `base`、`database`、`pyscenic`、`r` 各有一行 `OK` |

**下载仓库后请保留配套的 [pixi.toml](pixi.toml) 和 [pixi.lock](pixi.lock)。** 前者声明软件需求，后者固定具体版本和构建。无需手工重新初始化、逐个添加软件或复制别人的 `.pixi/`。

四个环境独立。`base` 处理通用文件，`database` 用于建库，`pyscenic` 用于调控网络推断和活性评分，`r` 用于 Seurat 对象、文件读写和下游统计绘图。每项安装成功后可以单独测试。

已有结果请换运行名，参见 [database 复测](00_environment/04_database.md#复测)、[pySCENIC 复测](00_environment/05_pyscenic.md#复测) 和 [R 复测](00_environment/06_r.md#复测)。还可以单独验证 [Dask 对照](00_environment/05_pyscenic.md#可选的-dask-对照) 和 [R 到 pySCENIC 的文件交换](00_environment/06_r.md#用-pyscenic-读回-loom)。

**正式运行 ctx 请使用 [04_network 的 run_ctx.py 和 check_ctx.py](04_network/docs/ctx.md)。** 直接执行 `pyscenic ctx` 仍会调用原版 0.12.1，存在[第 24 步发现的靶基因错位风险](02_database/docs/24_database_validation.md#原版与修正模式)。

## 维护和复测

只想确认环境是否可用时，先检查[安装状态](00_environment/07_management.md#检查安装状态)，再按需[单独复测](00_environment/07_management.md#逐项复测)。如需[预览更新](00_environment/07_management.md#预览更新)或[创建独立版本](00_environment/07_management.md#在新目录维护)，请保留原项目和原结果。

## 08–15 · 准备水稻参考数据

进入 [01_reference](01_reference/README.md) 选择需要的资料。每步都有下载、离线导入和独立复检方法，均使用 `base` 环境。

| 目标 | 对应说明 |
| --- | --- |
| 准备日本晴基因组、基因注释、TF 名单和 motif | [08 基础参考](01_reference/docs/08_reference.md) |
| 核对基因、转录本、蛋白、别名和历史编号 | [11 编号资料](01_reference/docs/11_gene_protein_ids.md) |
| 查日本晴官方代表转录本、代表蛋白、TE 相关模型和重复序列 | [15 MSU7 模型与重复序列](01_reference/docs/15_msu7_models_repeats.md) |
| 查看体外结合峰、信号及阴性对照 | [09 实验](01_reference/docs/09_GSE299004.md) · [10 同板对照](01_reference/docs/10_GSE299004_controls.md) · [12 OsWRKY11](01_reference/docs/12_GSE266156.md) · [13 OsBZIP](01_reference/docs/13_GSE207402.md) · [14 日本晴冷响应](01_reference/docs/14_rice_cold_regulome.md) |

从头建库需要第 08 和 11 步十组原件（约 171 MB），以及第 15 步模型组（约 33 MB）。重复序列组、DAP-seq 峰表及信号可按需另取。若 RAP–MSU 网站返回维护页，请看[第 08 步的本地导入](01_reference/docs/08_reference.md#离线导入)。

## 16 · 日本晴 MSU7 基因注释标准化

按[第 16 步说明](02_database/docs/16_msu7_annotation.md)准备 `database` 环境和三组原件。先在项目根目录单独运行处理命令。已有 `02_database/gene_annotation/` 时直接复检。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/16_standardize.py
```

检查五份输出时只运行下面的命令。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_annotation.py
```

## 17 · TF 基因编号统一

先完成第 16 步，按[第 17 步说明](02_database/docs/17_tf_ids.md#准备输入)补齐第 08、11 步的编号资料。首次处理时执行下面的命令。已有 `02_database/tf_mapping/` 时直接复检。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/17_tf_ids.py
```

独立复检时运行下面的命令。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_tf_ids.py
```

`planttfdb_tfs.txt` 是 1,862 个 PlantTFDB 基因的单列名单。`tf_genes.tsv` 汇总各来源的 2,072 个不同基因。另有 72 条来源记录保留在[未定记录](02_database/docs/17_tf_ids.md#查看未定记录)中。

## 18 · 日本晴 MSU7 启动子序列提取

先完成第 16 步。按照[第 18 步说明](02_database/docs/18_promoters.md)对每个基因取一个注释 TSS，提取上游 2,000 bp、TSS 本身及下游 500 bp。使用第 16 步的原件和结果，不按 TF 名单筛选。已有 `02_database/promoters/` 时直接复检。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/18_extract_promoters.py
```

验证序列和区间时独立运行下面的命令。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_promoters.py
```

[三份结果](02_database/docs/18_promoters.md#读取结果)包括 55,986 条转录方向的序列、BED6 区间及选点说明表。完整窗口长 2,501 bp，参考序列边界处有 3 条截短。

## 19 · 水稻 TF motif 整理与标准化

按[第 19 步说明](02_database/docs/19_motifs.md)保留第 08 步三库原件和第 17 步对应表。无需第 18 步的序列。首次处理时运行下面的命令，已有 `02_database/motifs/` 时直接复检。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/19_standardize_motifs.py
```

单独复检三库矩阵、方向、逐条证据和 TF 配对。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_motifs.py
```

[四份结果](02_database/docs/19_motifs.md#读取结果)包括 1,421 个标准 MEME 矩阵、来源矩阵对照、14,986 条来源记录和 10,569 个不同的 TF–motif 配对。保留推断和转移关系，证据类型可逐条追溯。

## 20 · 水稻 TF–motif 证据分级与筛选

按[第 20 步说明](02_database/docs/20_motif_selection.md#准备输入)复检第 17、19 步。保留每个基因的实验来源配对。缺少时，只为 PlantTFDB 名单内的基因补充推断或转移配对。已有 `02_database/motif_selection/` 时直接复检。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/20_select_motifs.py
```

独立复检等级、去留原因、实验来源、待核实编号及 MEME 矩阵。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_motif_selection.py
```

[五份结果](02_database/docs/20_motif_selection.md#读取结果)记录全部 10,569 个配对的去留。主集保留 9,873 对、771 个基因和 1,331 个矩阵，其中 55 对有实验来源，9,818 对为间接证据。查看[按等级查询的示例](02_database/docs/20_motif_selection.md#使用示例)。

## 21 · 水稻 motif 矩阵转换为 Cluster-Buster 格式

先按[第 21 步说明](02_database/docs/21_clusterbuster.md#准备输入)复检第 20 步。将入选矩阵转换为 1,331 个 `.cb` 文件和一份编号清单。已有 `02_database/clusterbuster/` 时直接复检。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/21_convert_clusterbuster.py
```

独立核对清单、文件名、位点顺序和四列概率。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_clusterbuster.py
```

需要试读全部文件时，按[模拟序列测试](02_database/docs/21_clusterbuster.md#模拟序列测试)使用第 04 步安装的 `cbust`。查看[转换刻度](02_database/docs/21_clusterbuster.md#转换规则)及[结果路径](02_database/docs/21_clusterbuster.md#读取结果)。

## 22 · 水稻 pySCENIC motif–TF 注释表

先按[第 22 步说明](02_database/docs/22_motif_annotations.md#准备输入)确认第 20、21 步复检通过。必须等 `02_database/clusterbuster/motifs.txt` 就绪，不要同时启动 21 和 22。首次构建写出主表（9,873 对）和实验来源表（55 对）。已有 `02_database/motif_annotations/` 时直接复检。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/22_build_motif_annotations.py
```

独立复检从第 19、20 步还原配对来源，逐行核对两表。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_motif_annotations.py
```

已安装第 05 步环境时，可单独用 pySCENIC 0.12.1 读回。

```bash
pixi run --locked --no-install --offline -e pyscenic python -E -s -B 02_database/scripts/check_motif_annotations.py --test-pyscenic
```

主表中 9,818 对只有推断或转移证据。两列数值均为[兼容值](02_database/docs/22_motif_annotations.md#读取结果)，不会自动降低间接配对的权重。只考虑实验来源时，选用 `motif_annotations_experimental.tbl`。

## 23 · 日本晴 MSU7 启动子 cisTarget 排名库

先按[第 23 步说明](02_database/docs/23_cistarget.md#准备输入)复检第 18、21、22 步并确认建库工具可用。以下命令分别运行。已有完整库或筛选库时，跳过对应的生成命令。请在计算节点执行，示例申请 16 核，也可按[Slurm 示例](02_database/docs/23_cistarget.md#提交到-slurm)单独提交。

1. 构建完整库。每个 motif 对 55,986 个基因打分并排序，保留两个方向的分数表。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/23_build_cistarget.py --threads 16
```

2. 独立复检全部 74,517,366 个名次。先查看 `02_database/cistarget/motif_scores.tsv`，确认全同分行。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_cistarget.py
```

3. 需要供分析使用的排名库时，单独筛选。只移除所有基因得分相同的 motif，保留各行原始名次，同时按保留的编号选出两张配套注释表。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/23_filter_cistarget.py
```

4. 比对筛选结果、完整库和原注释，检查排除清单。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_cistarget.py --filtered
```

5. 已安装第 05 步环境时，使用 pySCENIC 0.12.1 读回筛选库及配套注释。

```bash
pixi run --locked --no-install --offline -e pyscenic python -E -s -B 02_database/scripts/check_cistarget.py --filtered --test-pyscenic
```

分析时优先选用 `02_database/cistarget_filtered/` 中的 `*.variable.genes_vs_motifs.rankings.feather`，同时选用该目录的一张 `.tbl`。查看[结果说明](02_database/docs/23_cistarget.md#读取结果)和[零分排查示例](02_database/docs/23_cistarget.md#为什么会全为零)。

## 24 · cisTarget 数据库验收与交付

[第 24 步说明](02_database/docs/24_database_validation.md)列出 TF 名单、8 组覆盖率、正式库的模拟对照和 [Slurm 示例](02_database/docs/24_database_validation.md#提交到-slurm)。**原版 pySCENIC 0.12.1 在这组测试中存在靶基因错位。** 下列 `aligned` 测试在临时副本恢复行序，保留正式库及原软件不动。直接执行 `pyscenic ctx` 不会自动获得修正。[查看原版对照](02_database/docs/24_database_validation.md#原版与修正模式)。

已有 `02_database/database_validation/ctx_test/aligned/` 时，只执行第 4 条。首次使用时，每次只运行一条。

1. [整理名单和覆盖统计](02_database/scripts/24_prepare_tf_lists.py)。主表对应 771 个 TF，实验来源表对应 28 个。

```bash
pixi run --locked --no-install --offline -e database python -I -B 02_database/scripts/24_prepare_tf_lists.py
```

2. [独立复检](02_database/scripts/check_database_validation.py)全部 2,072 个候选基因和分组统计。

```bash
pixi run --locked --no-install --offline -e database python -I -B 02_database/scripts/check_database_validation.py
```

3. [用正式筛选库分别测试两张表](02_database/scripts/24_test_pyscenic_ctx.py)。网络和表达值均为模拟数据。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 02_database/scripts/24_test_pyscenic_ctx.py aligned
```

4. 用正式排名重算 32 行模块记录的 AUC、NES、峰值位置和靶基因。

```bash
pixi run --locked --no-install --offline -e database python -I -B 02_database/scripts/check_database_validation.py --ctx aligned
```

## 25 · 单细胞表达矩阵准备

[第 25 步说明](03_expression/docs/25_single_cell.md)列出 Seurat 输入要求、四份参考表、[六细胞示例](03_expression/docs/25_single_cell.md#小型示例)和 [Slurm 示例](03_expression/docs/25_single_cell.md#提交到-slurm)。在计算节点使用第 06 步的 R 环境。先准备自己的 Seurat 列表 RDS。下面假设位于 `03_expression/inputs/annotated_list.rds`。也可以直接把输入参数改为已有文件的路径。

1. [提取 RNA 原始计数](03_expression/scripts/25_prepare_expression.R)。已有 `03_expression/single_cell/rice/` 时跳过本条。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/25_prepare_expression.R 03_expression/inputs/annotated_list.rds rice
```

2. 在同一原始输入上[独立复检](03_expression/scripts/check_expression.R)，检查最后的 `PASS  25`。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/check_expression.R 03_expression/inputs/annotated_list.rds rice
```

本次共 55,986 个基因、115,395 个细胞。先查看 [`sample_summary.tsv` 和各文件字段](03_expression/docs/25_single_cell.md#读取结果)。细胞按 `cell_id` 关联，基因与排名库按 `gene_id` 关联。

## 26 · 单细胞 metacell 构建

[第 26 步说明](03_expression/docs/26_metacells.md)包含[带 PCA 的模拟示例](03_expression/docs/26_metacells.md#小型示例)、聚类规则和 [Slurm 命令](03_expression/docs/26_metacells.md#提交到-slurm)。本步在同一器官、细胞类型和样本内聚类，按基因合计原始 RNA UMI。需要第 25 步各器官的 PCA。

1. [构建 metacell](03_expression/scripts/26_build_metacells.R)。已有 `03_expression/metacells/rice/` 时跳过本条。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/26_build_metacells.R 03_expression/single_cell/rice rice
```

2. [独立复检](03_expression/scripts/check_metacells.R)。确认末行显示 `PASS  26`。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/check_metacells.R 03_expression/single_cell/rice rice
```

本批次将 115,395 个细胞分为 3,522 个 metacell，保留 55,986 个基因和 349,662,500 个 UMI。先查看 [`group_summary.tsv` 和 `metacells.tsv`](03_expression/docs/26_metacells.md#读取结果)。

## 27 · metacell 表达基因过滤

[第 27 步说明](03_expression/docs/27_gene_filter.md)包含[筛选规则](03_expression/docs/27_gene_filter.md#筛选规则)、[模拟示例](03_expression/docs/27_gene_filter.md#小型示例)和 [Slurm 命令](03_expression/docs/27_gene_filter.md#提交到-slurm)。本步需要第 26 步的原始矩阵和 metacell 表、第 25 步基因表及正式 cisTarget 排名库。

1. [按检出率过滤基因](03_expression/scripts/27_filter_genes.R)。已有 `03_expression/gene_filter/rice/` 时跳过本条。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/27_filter_genes.R 03_expression/metacells/rice 03_expression/single_cell/rice/genes.tsv 02_database/cistarget_filtered/MSU7_TSS_up2000_down500.variable.genes_vs_motifs.rankings.feather rice
```

2. 对同一批输入[独立复检](03_expression/scripts/check_gene_filter.R)。确认末行显示 `PASS  27`。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/check_gene_filter.R 03_expression/metacells/rice 03_expression/single_cell/rice/genes.tsv 02_database/cistarget_filtered/MSU7_TSS_up2000_down500.variable.genes_vs_motifs.rankings.feather rice
```

本批次保留 27,980 个基因、3,522 个 metacell 和 349,537,486 个 UMI。可先看 [`gene_filter.tsv` 中的去留原因和 `metacells.tsv` 中过滤前后的 UMI](03_expression/docs/27_gene_filter.md#读取结果)。本步输出仍为原始计数。

## 28 · metacell 表达矩阵归一化

[第 28 步说明](03_expression/docs/28_normalization.md)包含[计算公式](03_expression/docs/28_normalization.md#归一化公式)、[四列手算示例](03_expression/docs/28_normalization.md#小型示例)和 [Slurm 命令](03_expression/docs/28_normalization.md#提交到-slurm)。使用同一批第 26、27 步的结果。保留第 27 步的基因行，用第 26 步全部基因的每列总 UMI 作分母。

1. [生成 log1p(CP10K) 表达矩阵](03_expression/scripts/28_normalize_metacells.R)。已有 `03_expression/normalized/rice/` 时跳过本条。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/28_normalize_metacells.R 03_expression/metacells/rice 03_expression/gene_filter/rice rice
```

2. [独立复检](03_expression/scripts/check_normalization.R)。确认末行显示 `PASS  28`。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 03_expression/scripts/check_normalization.R 03_expression/metacells/rice 03_expression/gene_filter/rice rice
```

本批次输出 27,980 个基因 × 3,522 个 metacell 的稀疏表达矩阵。参见 [`log1p_cp10k.rds` 和 `normalization.tsv` 的读取方法](03_expression/docs/28_normalization.md#读取结果)。归一化不改变原始计数文件。

## 29–34 · Loom、网络与活性

脚本和复检命令在各步链接中。已有同名结果时直接复检。在同一批次的目录中保持 `rice` 一致，换数据时同时更改输入和输出路径。以第 29 步为界，Loom 文件中的行是基因，pySCENIC 读回后列是基因。

| 步骤与命令 | 所需步骤 | 首先查看 |
| --- | --- | --- |
| [29 · 导出 metacell 表达矩阵](03_expression/docs/29_loom.md) | 28 | `03_expression/loom/rice/expression.loom` |
| [30 · 筛选网络推断用的 TF](04_network/docs/30_tfs.md) | 17、23、24、27、29 | `04_network/tfs/rice/grn_tfs.txt` |
| [31 · 用 GRNBoost2 推断候选网络](04_network/docs/31_grnboost2.md) | 29、30 | `04_network/grn/rice/adjacencies.tsv` |
| [32 · 用修正后的 ctx 筛选候选靶基因](04_network/docs/32_ctx.md) | 23、29、31 | `04_network/ctx/rice/ctx_main.tsv` |
| [33 · 计算 metacell 调控子活性](04_network/docs/33_aucell.md) | 29、32 主表 | `04_network/aucell/rice/auc.csv` |
| [34 · 整理 regulon 和成员证据](04_network/docs/34_regulons.md) | 32 主表、33 | `04_network/regulons/rice/regulons.tsv` |

**第 31 步是本批次最耗时的计算之一。** TF 名单和所有基因都确认无误后再提交。第 32 步使用主表运行，实验来源表可独立比较。后续 AUCell 保留所有合并后的正调控集合。最小 10 个成员只适用于 GMT/TXT 导出。

## 35–44 · 下游分析

第 35–40 步可按需选择，第 41 步需先完成 37 和 40。第 42 步直接匹配网络与调控子成员，供第 43、44 步查询。分析单位是 metacell，所有统计结果均为探索性证据。

| 步骤与命令 | 所需步骤 | 首先查看 |
| --- | --- | --- |
| [35 · 比较各器官的调控子活性](06_downstream/docs/35_organ_activity.md) | 26、33 | `06_downstream/organ_activity/rice/organ_mean.tsv` |
| [36 · 绘制一个 TF 的候选靶基因网络](06_downstream/docs/36_network.md) | 34 | `06_downstream/network/rice/network.graphml` |
| [37 · 调控子活性的 UMAP 和 PCA](06_downstream/docs/37_embedding.md) | 26、33 | `06_downstream/embedding/rice/umap.tsv` |
| [38 · 分解调控子活性方差](06_downstream/docs/38_variance.md) | 26、33 | `06_downstream/variance/rice/variance.tsv` |
| [39 · 计算器官和细胞类型特异性 RSS](06_downstream/docs/39_rss.md) | 26、33 | `06_downstream/rss/rice/rss_ranks.tsv` |
| [40 · 计算 CSI 并构建聚类树](06_downstream/docs/40_csi.md) | 26、33 | `06_downstream/csi/rice/csi.tsv` |
| [41 · 划分 CSI 模块并汇总活性](06_downstream/docs/41_modules.md) | 26、33、37、40 | `06_downstream/modules/rice/modules.tsv` |
| [42 · 核对 TF–靶基因边权](06_downstream/docs/42_importance.md) | 31、34 | `06_downstream/importance/rice/tf_target.tsv` |
| [43 · 扫描 TF–靶基因表达相关性](06_downstream/docs/43_correlations.md) | 26、29、33、42 | `06_downstream/correlations/rice/correlations.tsv` |
| [44 · 按器官查询一对基因](06_downstream/docs/44_pair.md) | 26、29、42 | `06_downstream/pair/rice_example1/by_organ.tsv` |

## 正式 ctx 入口与独立复检

[04_network 使用说明](04_network/docs/ctx.md)给出[自有数据的命令](04_network/docs/ctx.md#用自己的数据)、[实验来源表](04_network/docs/ctx.md#实验来源表)和 [Slurm 示例](04_network/docs/ctx.md#提交到-slurm)。两条命令分别执行，不会自动进入下一步。

下面用第 23 步正式排名库和第 24 步的模拟输入测试主表。无需第 25 步的 RDS。**已有 `05_tests/results/ctx/main/` 时只运行第 2 条。**

1. [运行带行序修正的 ctx](04_network/scripts/run_ctx.py)，生成 `ctx_main.tsv`。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/run_ctx.py 02_database/database_validation/ctx_test/aligned/simulated_edges.tsv 02_database/database_validation/ctx_test/aligned/simulated_expression.csv main 05_tests/results/ctx/main
```

2. [独立复检](04_network/scripts/check_ctx.py)原始输入和结果。预期最后一行显示 `PASS  ctx  main`，共 20 行通过。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/check_ctx.py 02_database/database_validation/ctx_test/aligned/simulated_edges.tsv 02_database/database_validation/ctx_test/aligned/simulated_expression.csv main 05_tests/results/ctx/main
```

对自己的网络，请替换候选边表、表达矩阵、注释范围和输出目录。保留原版安装，行序修正仅在此次调用的临时软件副本内生效。

## 目录结构

```text
workflow_scenic/
├── README.md
├── pixi.toml                    环境定义
├── pixi.lock                    锁定软件版本
├── 00_environment/              01–07 软件安装、管理和测试
├── 01_reference/                08–15 参考资料
│   ├── README.md                按用途选择步骤
│   ├── docs/                    各步说明和实验来源
│   ├── scripts/                 下载与只读复检
│   ├── tables/                  随仓库提供的清单
│   └── raw/                     本机获取的原件
├── 02_database/                 16–24 基因注释、TF 编号、启动子、motif、建库与验收
│   ├── README.md
│   ├── docs/                    操作方法和字段说明
│   ├── scripts/                 处理、只读复检和共用输入
│   ├── tables/                  随仓库提供的 PBM 样本清单
│   ├── gene_annotation/         本机生成的注释表、TSS 和染色体长度
│   ├── tf_mapping/              本机生成的 TF 名单、来源和候选依据
│   ├── promoters/               本机生成的启动子序列、BED 和起点说明表
│   ├── motifs/                  本机生成的标准矩阵、来源明细和 TF 配对
│   ├── motif_selection/         本机生成的证据分级、筛选结果和待核实记录
│   ├── clusterbuster/           本机生成的 .cb 矩阵和编号清单
│   ├── motif_annotations/       本机生成的 pySCENIC 注释主表和实验来源表
│   ├── cistarget/               本机生成的完整排名库、分数表和汇总
│   ├── cistarget_filtered/      排除全同分行的排名库、排除清单及配套注释
│   └── database_validation/     TF 名单、覆盖统计及正式库的模拟测试
├── 03_expression/               25–29 计数、metacell、过滤、归一化与 Loom
│   ├── single_cell/             细胞注释、基因表、样本统计和可用的 PCA
│   ├── metacells/               聚合矩阵、成员表、每列统计和分组汇总
│   ├── gene_filter/             过滤后矩阵、去留理由、每列和分组统计
│   ├── normalized/              log1p(CP10K) 稀疏矩阵与每列归一化统计
│   └── loom/                    用于 pySCENIC 的表达矩阵
├── 04_network/                  30–34 网络和活性
│   ├── tfs/                     GRN 候选因子和去留理由
│   ├── grn/                     GRNBoost2 边表
│   ├── ctx/                     motif 富集与候选靶基因
│   ├── aucell/                  活性矩阵
│   └── regulons/                完整成员和基因集
├── 05_tests/                    模拟输入和软件测试
│   └── results/                 本机测试结果
├── 06_downstream/               35–44 下游分析
│   ├── organ_activity/          器官均值和活性分布
│   ├── network/                 指定 TF 的靶基因网络
│   ├── embedding/               UMAP、PCA 和载荷
│   ├── variance/                方差分解和拟合标记
│   ├── rss/                     器官与细胞类型特异性
│   ├── csi/                     共活性矩阵和树
│   ├── modules/                 聚类切分和模块活性
│   ├── importance/              调控子成员与 GRN 权重
│   ├── correlations/            表达相关性和排序
│   └── pair/                    基因对及器官分组查询
├── .pixi/                       本机环境
├── tools/                       本机安装的附加工具
└── versions/                    本机保留的历史源码
```

图中包括将来在本机生成的目录。源码只提供配置、说明、脚本、参考清单和小型测试输入。安装目录、分析结果、作业日志、下载的原件和历史版本由使用者自己保管。无需预建输出目录。需要独立副本时使用[第 07 步](00_environment/07_management.md#在新目录维护)。
