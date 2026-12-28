# 06_downstream · 调控子活性与 TF–靶基因分析

[项目首页](../README.md) · [步骤依赖](../WORKFLOW.md#步骤依赖) · [网络推断](../04_network/README.md) · [无需正式库的练习](../05_tests/README.md#练习-aucell-和下游分析)

使用本版 [R](../00_environment/06_r.md) 和 [pySCENIC](../00_environment/05_pyscenic.md) 环境。进入含 `pixi.toml` 的项目目录，每次运行一个脚本，确认自己的输出后独立复检。下表中的结果路径相对 `06_downstream/`。

| 步骤与命令 | 所需步骤 | 首先查看 |
| --- | --- | --- |
| [35 · 比较各器官的调控子活性](docs/35_organ_activity.md) | 26、33 | `organ_activity/rice/organ_mean.tsv` |
| [36 · 绘制一个 TF 的候选靶基因网络](docs/36_network.md) | 34 | `network/rice/network.graphml` |
| [37 · 调控子活性的 UMAP 和 PCA](docs/37_embedding.md) | 26、33 | `embedding/rice/umap.tsv` |
| [38 · 分解调控子活性方差](docs/38_variance.md) | 26、33 | `variance/rice/variance.tsv` |
| [39 · 计算器官和细胞类型特异性 RSS](docs/39_rss.md) | 26、33 | `rss/rice/rss_ranks.tsv` |
| [40 · 计算 CSI 并构建聚类树](docs/40_csi.md) | 26、33 | `csi/rice/csi.tsv` |
| [41 · 划分 CSI 模块并汇总活性](docs/41_modules.md) | 26、33、37、40 | `modules/rice/modules.tsv` |
| [42 · 核对 TF–靶基因边权](docs/42_importance.md) | 31、34 | `importance/rice/tf_target.tsv` |
| [43 · 扫描 TF–靶基因表达相关性](docs/43_correlations.md) | 26、29、33、42 | `correlations/rice/correlations.tsv` |
| [44 · 按器官查询一对基因](docs/44_pair.md) | 26、29、42 | `pair/rice_example1/by_organ.tsv` |

## 选取分析路径

- 要看各器官的平均活性和分布，先读第 35 步。问某个调控子更集中在哪类细胞，读第 39 步。二者统计量不同。
- 要看整体活性结构，分别运行第 37、40 步，再做第 41 步。第 38 步单独评估器官、细胞类型和重复标签的方差分量。先检查模型警告，再读比例。
- 要查一条边的来源，从第 34 步 `members.tsv` 的 `motif_grade` 开始。第 36 步看一个 TF 的全部非自身边，第 42 步匹配原 GRN 权重，再用第 43、44 步检查整体与分器官的表达相关性。第 44 步也可以查询未入选的基因对。

## 读表与解释

1. **分组**。用第 26 步 `metacells.tsv` 关联 `auc.csv` 的 `Cell`。按编号匹配，保留所有 metacell。用 `is_unknown_cell_type` 识别未知标签，合并为 `Unknown` 用于展示和分组。每个 metacell 等权，未按其中的细胞数加权。
2. **恒定活性**。第 37 步从 PCA 排除恒定列，第 38 步明确标记，第 39 步对零和集合返回 `NA`，第 40、41 步的恒定行保留并不参加聚类，第 43 步完整表保留、排序表跳过。各步均从这次 AUC 识别，没有固定排除某个 TF。
3. **图表**。单图同时给出 PDF 与 PNG。RSS 排名 PDF 每组一页。画图脚本只负责当前分析，不会启动其他步骤。图形复检检查文件格式与对应数据，最终标注和可读性需在实际图上查看。
4. **统计边界**。同一样本中的 metacell 共享来源，样本量不能按全部 metacell 数理解。本批次中，[不同器官取样日龄不同](../03_expression/docs/25_single_cell.md#输入要求)，无法在此设计下分离器官与时间的全部影响。组间比例差异可能影响总体相关性，名义 P 值和排名仅作探索。没有将相关性或调控子成员当成直接结合的证明。

## 复测与换批次

生成命令与复检命令都要替换相同的路径和参数。每步只接受新的输出目录。第 41 步还能更改模块数，第 36、44 步可指定目标基因。请按[第 07 步](../00_environment/07_management.md#在新目录维护)保留历史结果和独立源码。运行结果不会随 GitHub 源码分发。
