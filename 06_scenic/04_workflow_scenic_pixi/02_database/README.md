# 02_database · 水稻 cisTarget 数据库构建

[项目首页](../README.md) · [步骤依赖](../WORKFLOW.md#步骤依赖) · [参考数据](../01_reference/README.md) · [16 基因注释](docs/16_msu7_annotation.md) · [17 TF 编号](docs/17_tf_ids.md) · [18 启动子](docs/18_promoters.md) · [19 motif](docs/19_motifs.md) · [20 证据分级](docs/20_motif_selection.md) · [21 格式转换](docs/21_clusterbuster.md) · [22 motif–TF 注释](docs/22_motif_annotations.md) · [23 排名库](docs/23_cistarget.md) · [24 验收与交付](docs/24_database_validation.md)

在 Linux 服务器含 `pixi.toml` 的项目目录执行。首次建库先准备[11 组原件](../01_reference/README.md#正式建库所需的原件)。每次运行一条命令，等作业结束并通过复检后再使用它的输出。已有结果时直接复检。

| 要执行的步骤 | 必须先准备好 |
| --- | --- |
| 16 基因注释 | 08 的 `msu7`、11 的 `msu7_proteins`、15 的 `msu7_models` |
| 17 TF 编号 | 16 的注释、08 和 11 其余八组资料及仓库内清单 |
| 18 启动子 | 16 的注释和配套原件 |
| 19–20 整理及筛选 motif | 17 的 TF 对照表、三库原件及 `tables/20_pbm_samples.tsv`。先做 19，再做 20 |
| 21 Cluster-Buster | 20 的筛选矩阵及配对 |
| 22 注释表 | 19、20 的证据和 **21 的 `clusterbuster/motifs.txt`**，不能与 21 同时启动 |
| 23 排名库 | 18、21、22 通过复检，另需 04 的建库工具。先建完整库，复检后再生成筛选库 |
| 24 验收 | 17 的 TF 资料、19 和 20 的配对、23 的正式筛选库，依次准备 TF 名单、进行模拟测试和独立复检 |

**重要**　[第 24 步](docs/24_database_validation.md#原版与修正模式)发现原版 `pyscenic ctx` 可能把靶基因分配给错误的 motif。正式筛选请使用 [04_network 的行序修正入口和独立复检](../04_network/docs/ctx.md)。

## 16 · 日本晴 MSU7 注释标准化

先按[第 16 步准备输入](docs/16_msu7_annotation.md#准备输入)。[处理脚本](scripts/16_standardize.py)保留全部基因和转录本，按基因和不同转录起始位点（TSS）整理坐标。已有 `gene_annotation/` 时跳过处理。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/16_standardize.py
```

[只读复检](scripts/check_annotation.py)核对五份结果和原件。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_annotation.py
```

## 17 · TF 基因编号统一

先按[第 17 步准备输入](docs/17_tf_ids.md#准备输入)补齐第 08、11 步编号资料。[处理脚本](scripts/17_tf_ids.py)把各来源记录对应到第 16 步的 MSU7 基因表。已有 `tf_mapping/` 时跳过处理。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/17_tf_ids.py
```

[只读复检](scripts/check_tf_ids.py)核对四份结果和原件。完成后看[来源计数](docs/17_tf_ids.md#来源和计数)及[未定记录](docs/17_tf_ids.md#查看未定记录)。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_tf_ids.py
```

## 18 · 日本晴 MSU7 近端启动子提取

按[第 18 步说明](docs/18_promoters.md#准备输入)保留第 16 步的原件和注释。[处理脚本](scripts/18_extract_promoters.py)为全部基因各选择一个 TSS，取上游 2,000 bp、TSS 和下游 500 bp。负链按转录方向输出。已有 `promoters/` 时跳过处理。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/18_extract_promoters.py
```

[只读复检](scripts/check_promoters.py)用原始模型和基因组逐碱基检查三份结果。了解[如何选起点](docs/18_promoters.md#选择起点)或[查看截短基因和含 N 的窗口](docs/18_promoters.md#读取结果)。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_promoters.py
```

## 19 · 水稻 TF motif 整理与标准化

按[第 19 步准备输入](docs/19_motifs.md#准备输入)保留三库原件和第 17 步结果。[处理脚本](scripts/19_standardize_motifs.py)归一化矩阵，合并同向或反向互补后数值一致的记录。推断和跨物种转移均保留。已有 `motifs/` 时跳过处理。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/19_standardize_motifs.py
```

[只读复检](scripts/check_motifs.py)从三库原件重算概率和归组，逐条核对证据及基因配对。查看[字段说明](docs/19_motifs.md#读取结果)或[查询示例](docs/19_motifs.md#使用示例)。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_motifs.py
```

## 20 · 水稻 TF–motif 证据分级与筛选

按[第 20 步准备输入](docs/20_motif_selection.md#准备输入)复检第 17、19 步。[处理脚本](scripts/20_select_motifs.py)逐对分级，按基因保留实验配对。缺少时仅为 PlantTFDB 名单内的基因补充推断或转移关系。已有 `motif_selection/` 时跳过处理。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/20_select_motifs.py
```

[只读复检](scripts/check_motif_selection.py)另从来源清单和编号表重建保留范围，核对五份结果。查看[分级与筛选](docs/20_motif_selection.md#分级与筛选)、[结果字段](docs/20_motif_selection.md#读取结果)或[按配对查询](docs/20_motif_selection.md#使用示例)。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_motif_selection.py
```

## 21 · 水稻 motif 矩阵转换为 Cluster-Buster 格式

按[第 21 步准备输入](docs/21_clusterbuster.md#准备输入)复检第 20 步。[处理脚本](scripts/21_convert_clusterbuster.py)只读取 `motif_selection/selected.meme` 和 `motif_selection/selected_pairs.tsv`。每个矩阵单独写成 `.cb` 文件，每个位点四列合计 1,000。已有 `clusterbuster/` 时跳过处理。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/21_convert_clusterbuster.py
```

[独立复检](scripts/check_clusterbuster.py)核对清单和全部 66,472 个还原概率。也可单独做[模拟序列测试](docs/21_clusterbuster.md#模拟序列测试)。查看[结果路径](docs/21_clusterbuster.md#读取结果)和[查询示例](docs/21_clusterbuster.md#使用示例)。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_clusterbuster.py
```

## 22 · 水稻 pySCENIC motif–TF 注释表

先按[第 22 步准备输入](docs/22_motif_annotations.md#准备输入)确认第 20、21 步复检通过。[处理脚本](scripts/22_build_motif_annotations.py)生成主表及实验来源子表。已有 `motif_annotations/` 时跳过处理。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/22_build_motif_annotations.py
```

[独立复检脚本](scripts/check_motif_annotations.py)从第 19 步逐条证据和第 20 步实验来源明细核对两张表。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_motif_annotations.py
```

已安装第 05 步环境时，可单独运行[pySCENIC 读回测试](docs/22_motif_annotations.md#用-pyscenic-读回)。

```bash
pixi run --locked --no-install --offline -e pyscenic python -E -s -B 02_database/scripts/check_motif_annotations.py --test-pyscenic
```

主表有 9,873 对，其中 9,818 对仅有间接证据。实验来源表有 55 对，其中 3 对可追溯到日本晴 DNA。两表的 q 值和同源一致性列只用于兼容读表和评分。查看[字段解释](docs/22_motif_annotations.md#读取结果)和[按配对查询的示例](docs/22_motif_annotations.md#使用示例)。

## 23 · 日本晴 MSU7 启动子 cisTarget 排名库

先按[第 23 步说明](docs/23_cistarget.md#准备输入)复检第 18、21、22 步并确认建库工具可用。以下命令分别运行。已有完整库或筛选库时，跳过对应的生成命令。请在计算节点执行，示例申请 16 核，也可按[Slurm 示例](docs/23_cistarget.md#提交到-slurm)单独提交。

1. [构建完整库](scripts/23_build_cistarget.py)。每个 motif 对 55,986 个基因打分并排序，保留两个方向的分数表。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/23_build_cistarget.py --threads 16
```

2. [独立复检](scripts/check_cistarget.py)全部 74,517,366 个名次。先查看 `cistarget/motif_scores.tsv`，确认全同分行。

```bash
pixi run --locked --no-install --offline -e database python -E -s -B 02_database/scripts/check_cistarget.py
```

3. 需要供分析使用的排名库时，[单独筛选](scripts/23_filter_cistarget.py)。只移除所有基因得分相同的 motif，保留各行原始名次，同时按保留的编号选出两张配套注释表。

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

分析时优先选用 `cistarget_filtered/` 中的 `*.variable.genes_vs_motifs.rankings.feather`，同时选用该目录的一张 `.tbl`。查看[结果说明](docs/23_cistarget.md#读取结果)和[单矩阵诊断脚本](scripts/check_cistarget_score.py)的[零分排查示例](docs/23_cistarget.md#为什么会全为零)。

## 24 · cisTarget 数据库验收与交付

[第 24 步说明](docs/24_database_validation.md)列出 TF 名单、8 组覆盖率、正式库的模拟对照和 [Slurm 示例](docs/24_database_validation.md#提交到-slurm)。**原版 pySCENIC 0.12.1 在这组测试中存在靶基因错位。** 下列 `aligned` 测试在临时副本恢复行序，保留正式库及原软件不动。直接执行 `pyscenic ctx` 不会自动获得修正。[查看原版对照](docs/24_database_validation.md#原版与修正模式)。

已有 `02_database/database_validation/ctx_test/aligned/` 时，只执行第 4 条。首次使用时，每次只运行一条。

1. [整理名单和覆盖统计](scripts/24_prepare_tf_lists.py)。主表对应 771 个 TF，实验来源表对应 28 个。

```bash
pixi run --locked --no-install --offline -e database python -I -B 02_database/scripts/24_prepare_tf_lists.py
```

2. [独立复检](scripts/check_database_validation.py)全部 2,072 个候选基因和分组统计。

```bash
pixi run --locked --no-install --offline -e database python -I -B 02_database/scripts/check_database_validation.py
```

3. [用正式筛选库分别测试两张表](scripts/24_test_pyscenic_ctx.py)。网络和表达值均为模拟数据。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 02_database/scripts/24_test_pyscenic_ctx.py aligned
```

4. 用正式排名重算 32 行模块记录的 AUC、NES、峰值位置和靶基因。

```bash
pixi run --locked --no-install --offline -e database python -I -B 02_database/scripts/check_database_validation.py --ctx aligned
```

## 目录结构

```text
02_database/
├── README.md
├── docs/
│   ├── 16_msu7_annotation.md   输入和 TSS 坐标说明
│   ├── 17_tf_ids.md            编号规则、字段和查询示例
│   ├── 18_promoters.md         窗口、链方向、边界和核对示例
│   ├── 19_motifs.md            概率、方向、证据和配对查询
│   ├── 20_motif_selection.md   证据分级、筛选与实验追溯
│   ├── 21_clusterbuster.md     矩阵格式、转换刻度和模拟序列测试
│   ├── 22_motif_annotations.md  注释表的选择、构建与读回
│   ├── 23_cistarget.md          建库、全同分排查、筛选与复检
│   └── 24_database_validation.md   名单、覆盖率、正式库测试与行顺序修正
├── scripts/
│   ├── 16_standardize.py       注释标准化
│   ├── check_annotation.py     第 16 步复检
│   ├── msu7_inputs.py          MSU7 原件、路径和列名
│   ├── 17_tf_ids.py            TF 编号统一
│   ├── check_tf_ids.py         第 17 步复检
│   ├── tf_inputs.py            TF 来源和对照表读取
│   ├── 18_extract_promoters.py 提取每个基因的近端启动子
│   ├── check_promoters.py      第 18 步复检
│   ├── 19_standardize_motifs.py  标准化三库矩阵和 TF 配对
│   ├── check_motifs.py         第 19 步复检
│   ├── motif_inputs.py         三库输入与证据字段
│   ├── 20_select_motifs.py     按 TF 筛选并输出配对和矩阵
│   ├── check_motif_selection.py  第 20 步复检
│   ├── selection_inputs.py     第 17、19 步输入与证据表头
│   ├── 21_convert_clusterbuster.py  将入选矩阵逐个写入 .cb
│   ├── check_clusterbuster.py  第 21 步复检与可选的程序试读
│   ├── 22_build_motif_annotations.py  按配对写出两张注释表
│   ├── check_motif_annotations.py  第 22 步复检与可选的 pySCENIC 读回
│   ├── 23_build_cistarget.py   扫描全部启动子，生成完整库和分数汇总
│   ├── 23_filter_cistarget.py  分开保存有效排名与配套注释
│   ├── check_cistarget.py      第 23 步独立复检及 pySCENIC 读回
│   ├── check_cistarget_score.py  单独复扫一个 motif，排查零分
│   ├── 24_prepare_tf_lists.py  两份 TF 名单和覆盖统计
│   ├── 24_test_pyscenic_ctx.py  以正式库分别测试两种注释范围
│   └── check_database_validation.py  独立复核名单与模拟 ctx 输出
├── tables/                     随仓库提供
│   └── 20_pbm_samples.tsv      26 个 PBM 构建体与 52 个 GEO 样本号
├── gene_annotation/            第 16 步本地生成
│   ├── genes.tsv               每个基因一行
│   ├── transcripts.tsv         每个转录本一行
│   ├── tss.tsv                 每个基因的每个不同起点一行
│   ├── tss.bed                 对应单碱基 BED6 区间
│   └── chrom.sizes             14 条参考序列的长度
├── tf_mapping/                 第 17 步本地生成
│   ├── planttfdb_tfs.txt       PlantTFDB 1,862 个基因，无表头
│   ├── tf_genes.tsv            各来源已对应的 2,072 个不同基因
│   ├── tf_id_map.tsv           4,048 条来源记录，含 72 条未定
│   └── rap_evidence.tsv        1,527 个 RAP 编号和候选依据
├── promoters/                  第 18 步本地生成
│   ├── promoters.fa            55,986 条按转录方向排列的序列
│   ├── promoters.bed           一条序列对应一个 BED6 区间
│   └── promoters.tsv           起点依据、实际长度及 N 数量
├── motifs/                     第 19 步本地生成
│   ├── motifs.meme             1,421 个标准矩阵
│   ├── motif_map.tsv           1,814 个来源矩阵号及对应方向
│   ├── tf_motif_evidence.tsv   14,986 条来源记录及证据类型
│   └── tf_motif_pairs.tsv      10,569 个不同配对，涉及 797 个基因
├── motif_selection/            第 20 步本地生成
│   ├── selected_pairs.tsv      9,873 个入选配对，涉及 771 个基因
│   ├── selected.meme           入选的 1,331 个矩阵
│   ├── pair_decisions.tsv      10,569 个配对的等级、去留与原因
│   ├── experimental_sources.tsv  55 个实验配对的 60 条来源
│   └── review.tsv              335 条待核实的来源记录
├── clusterbuster/              第 21 步本地生成
│   ├── motifs.txt              1,331 个矩阵编号，单列无表头
│   └── motifs/                 1,331 个 .cb，每个文件一个矩阵
├── motif_annotations/         第 22 步本地生成
│   ├── motif_annotations.tbl   9,873 个配对，含 A、B、C 级
│   └── motif_annotations_experimental.tbl  55 个实验来源配对，含 A、B 级
├── cistarget/                  第 23 步本地生成的完整库
│   ├── *.genes_vs_motifs.rankings.feather  1,331 个 motif × 55,986 个基因
│   ├── *.genes_vs_motifs.scores.feather    每个 motif 一行的分数表
│   ├── *.motifs_vs_genes.scores.feather    每个基因一行的分数表
│   └── motif_scores.tsv        每个 motif 的正分基因数、最低分、最高分及是否全同分
├── cistarget_filtered/         第 23 步单独筛选生成
│   ├── *.variable.genes_vs_motifs.rankings.feather  建议分析时使用
│   ├── excluded_motifs.tsv     被移除的矩阵编号及原因
│   ├── motif_annotations.tbl   配套主表
│   └── motif_annotations_experimental.tbl  配套实验来源表
└── database_validation/        第 24 步独立生成
    ├── annotated_tfs.txt       主表 771 个 TF
    ├── experimental_tfs.txt    实验来源 28 个 TF
    ├── tf_coverage.tsv         全部候选基因及缺失原因
    ├── database_summary.tsv    8 组覆盖统计
    └── ctx_test/
        ├── aligned/            临时副本通过复检的模拟结果
        └── original/           可选原版对照，已知靶基因错位
```

源码包不含十个本地结果目录。第 17 步和第 18 步分别依赖第 16 步。第 19 步使用第 08 步与第 17 步的输入和结果，无需启动子序列。第 20 步依赖第 17、19 步结果和仓库里的来源清单，无需重新分析 DAP-seq 数据。第 21 步依赖第 20 步入选的矩阵和配对表，用程序试读时仅使用模拟序列。第 22 步构建和复检使用第 19、20、21 步结果。第 23 步用第 18 步启动子和第 21 步矩阵建库，用第 22 步注释核对并生成配套子表。第 24 步使用第 17、19、20、23 步的结果。未分析真实单细胞样本。
