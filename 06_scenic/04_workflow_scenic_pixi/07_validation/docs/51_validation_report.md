# 51 · 验证结果可视化与汇总报告

[项目首页](../../README.md) · [验证模块](../README.md) · [51A 绘图](../scripts/51_validation_plots.R) · [各图绘制函数](../scripts/validation_panels.R) · [51B 报告](../scripts/51_validation_report.py) · [独立复检](../scripts/check_validation_report.py)

这一步把第 45–50 步的结论放在同一份报告中。沿用[第 50 步](50_evidence_integration.md)的名单和阈值。**不重新识别峰，不重新推断网络，也不增加筛选条件。**

已有结果时在 `07_validation/report/rice/` 打开 **`report.html`**。报告可以离线阅读，包含八张图、中文解读、九页英文图册下载和稳健关系查询。只需检查结果时直接跳到[完整复检](#完整复检)。结果文件和上游正式数据不随纯源码分发。

[第 52 步模拟练习](../../05_tests/validation/README.md)在教学目录中运行。该练习的 51A、51B 命令末尾加 `--demo`，用于标记图和网页中的模拟结果。下面的正式命令无需此参数。

## 运行前

从含 `pixi.toml` 和 `pixi.lock` 的项目根目录执行。需准备好 [Pixi](../../00_environment/07_management.md)、base 和 r 环境。绘图使用 R 的 data.table 和 Cairo 图形设备，报告与复检只用 Python 标准库。集群用户可改用[单独提交的命令](#提交到-slurm)。

先确认下列 **11 份 TSV** 已通过各步复检，且来自同一批数据。路径均相对于 `07_validation/`。批次名示例为 `rice`，换批次时统一替换。第一次运行不要手动创建输出目录。

| 来源 | 路径 | 文件 |
| --- | --- | --- |
| [47 匹配和置换](47_enrichment.md) | `enrichment/rice/permute/` | `by_tf.tsv`、`pairs.tsv`、`permutation_counts.tsv` |
| [48 峰内位置](48_motif_position.md) | `motif_position/rice/centrality/` | `anchors.tsv` |
| [49 参数比较](49_robustness.md) | `robustness/rice/grid/` | `grid.tsv`、`by_edge.tsv` |
| [49 排除 TF](49_robustness.md) | `robustness/rice/influence/` | `background.tsv`、`position.tsv` |
| [50 证据整合](50_evidence_integration.md) | `integration/rice/` | `summary.tsv`、`all_edges.tsv`、`robust_edges.tsv` |

## 51A 绘图

**一次只运行一条命令。** 第一项生成图和底表。参数依次为上游批次名和新输出目录。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/51_validation_plots.R rice 07_validation/report/rice
```

看到 `DONE  51A` 后打开 `validation.pdf`，检查封面和图 A–H。每图在 `figures/` 另存一份 PDF、SVG 和 300 dpi PNG（3000 × 2100 像素）。在 `data/` 用同名 TSV 查看数字。先独立复检这些结果。

```bash
pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/check_validation_report.py rice 07_validation/report/rice --plots-only
```

退出码为零，八张表各显示 `OK`，末行含 `PASS  51A  tables 8 figures 24 pages 9` 时再做 51B。

## 51B 生成中文报告

第一项参数为已复检的目录，第二项为新的报告文件。脚本只创建这份文件。

```bash
pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/51_validation_report.py 07_validation/report/rice 07_validation/report/rice/report.html
```

看到 `DONE  51B` 后，用浏览器打开 `report.html`。图和 PDF 均已嵌入，单独复制该文件也能阅读。页面末尾可搜索 TF、靶基因或 motif 编号，输入部分编号也可匹配。清空搜索框恢复所有行。窄屏可放大图表后左右滑动。检索只改变显示，打印时包含完整名单。

**注意数据范围。** 即使页面筛选后只显示一行，HTML 仍含全部稳健关系及代表位点。只需分享图件时单独取 `validation.pdf` 或相应单图。不要把正式报告、底表或作业日志加入源码包。

## 完整复检

```bash
pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/check_validation_report.py rice 07_validation/report/rice
```

复检只读。它先执行全部 51A 检查，再逐项比较 HTML 数字、内嵌的 SVG、PDF 和稳健关系明细。**两行 PASS 都应出现，且退出码应为零。** 本批末尾如下。

```text
PASS  51A  tables 8 figures 24 pages 9
PASS  51B  figures 8 pages 9 edges 187 limited 4
```

复检从第 50 步全表恢复分层、两个峰顶的距离和关系名单。从第 47 步匹配组和置换计数复算背景期望、置换分位数和 BH 校正值，按 48 的峰内可用位置及 49 的逐条距离重算排除比较、参数网格与纳入次数。绘图和复检互不调用。复检覆盖数据、文件结构和嵌入内容，图上文字的可读性仍请打开图册查看。原始峰、信号、位点扫描与置换采样由各自上游步骤复检。

若目录或文件已存在，生成程序会停止。重算时可把四条命令中的 `07_validation/report/rice` 统一换为 `07_validation/report/redo`，保留上游批次名 `rice`。如果绘图已完成但还没有 `report.html`，从 51A 只读复检开始。完整复检读取所给目录内的 `report.html`，请沿用这个文件名。

## 如何读图

以下数字对应本批日本晴 MSU7 和第 18 步启动子范围。条数按 `TF` 与 `target` 共同计数。各层有包含关系，不能累加。

| 图和底表 | 读图要点与本批结果 |
| --- | --- |
| A · `A_selection.tsv` | 条长表示相对上一层的保留率。19,424 条非自身关系中有 1,999 条可比较。628 条获多样本峰顶及同板信号支持，521 条为 P1 或 P2，364 条为 P1。333 条近峰顶 P1 中有 **187 条**在全部 96 种设置中命中，占 56.2%。另 4 条仅能评估 64 种，全部命中，单列 |
| B · `B_coverage.tsv` | 17,425 条没有对应实验。849 条有可比实验但峰区间无交集。下方五类都以 1,999 条为分母。冷响应峰表用过 motif 条件，95 条区间相交只作补充 |
| C · `C_grades.tsv` | P1、P2、P3、P4 各 364、157、101、6 条。P1 要求跨板峰顶互相支持、唯一归属，且两个样本信号均高于各自同板最高对照。P3 和 P4 留待复核 |
| D · `D_enrichment.tsv` | 1,541 条匹配成功，含 363 条 P1，约为背景期望的 3.75 倍。8 个 TF 中有 7 个观察值高于期望且 q < 0.05。横线是每个 TF 组内 10,000 次置换比例的中央 95% 范围，不表示效应量置信区间。背景期望为零时倍数为 `NA`，仍可能有 q 值 |
| E · `E_distance.tsv` | 取同一完整位点中心到两个峰顶的较远距离，保留半碱基，分组包含右端点。位点扫描的名义 P ≤ 1e−4。539/628 条距两峰顶均 ≤ 50 bp，62 条没有共同位点，仍计入分母。只看 P1，任一合格峰对为 333/364，预先固定峰对为 322/364 |
| F · `F_sensitivity.tsv` | 2 种对照条件 × 2 种选峰方式 × 2 种序列范围 × 3 个位点阈值 × 4 个距离，共 96 格。数字为命中数，颜色按纳入数归一。最高对照、任一合格峰对、全部序列和 50 bp 下，最严一档命中 234 条，纳入 364 条，可评估 356 条 |
| G · `G_exclusion.tsv` | 分别比较匹配背景和固定峰对下的峰内位置期望。去掉近峰顶 P1 名单贡献最多的两个 TF 后，两项分别从 3.75、1.89 倍变为 2.71、1.86 倍。两列坐标轴不同，逐行保留原匹配和门槛 |
| H · `H_network.tsv` | 7 个 TF、187 条稳健关系、187 个不同靶基因。每条辐线代表一个靶基因，按编号从正上方顺时针排列。中心数字为关系数。表中代表位点为 MSU7 正向坐标，从 0 开始，包含起点，不含终点。查看原峰、样本或方向时按两个编号回查 `integration/rice/all_edges.tsv` |

**两种检验都针对 TF。** D 的四项指标共同做 BH 校正。H 用固定峰对的 P1 位置检验，沿用第 48 步 P1 和 P1+P2 的共同校正。5 个 TF 达到 q ≤ 0.05，对应 176 条稳健关系。另 11 条所属的两个 TF 未过线，仍保留。无法检验时单独记 `NA`。不能把 TF 的 q 赋给单条关系作为显著性。

**解释边界。** 峰和信号来自同批数据，96 种参数设置也复用了相同数据。628 条关系所用 TF–motif 配对仍属[第 20 步 C 级](../../02_database/docs/20_motif_selection.md)。这批结果可用于体外结合候选排序，无法据此判定体内因果调控、方向或细胞类型特异性。

## 提交到 Slurm

以下命令分别替代前面的四条命令。根据所在集群指定账户和分区，并保证计算节点能找到 Pixi。每次提交一项，确认作业为 `COMPLETED`、退出码为 `0:0`，并核对相应日志后再手动选择下一项。

**绘图**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=4G --time=00:15:00 --output=07_validation/51_A_run_%j.out --wrap="pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/51_validation_plots.R rice 07_validation/report/rice"
```

**只读复检图件和底表**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=4G --time=00:15:00 --output=07_validation/51_A_check_%j.out --wrap="pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/check_validation_report.py rice 07_validation/report/rice --plots-only"
```

**生成报告**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=4G --time=00:15:00 --output=07_validation/51_B_run_%j.out --wrap="pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/51_validation_report.py 07_validation/report/rice 07_validation/report/rice/report.html"
```

**完整复检**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=4G --time=00:15:00 --output=07_validation/51_B_check_%j.out --wrap="pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/check_validation_report.py rice 07_validation/report/rice"
```

完整复检通过后到此停止。
