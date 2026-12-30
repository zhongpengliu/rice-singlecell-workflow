# 52 · 用 25 条模拟候选关系练习第 45–51 步

[项目首页](../../README.md) · [其他练习](../README.md) · [正式验证流程](../../07_validation/README.md) · [逐条答案](expected.tsv)

**练习目标**　读懂一条 TF–靶基因关系如何从峰表进入最终名单，并能解释另一条为何被排除。先比较同一 TF `DEMO_A` 的三个靶基因 `A01`、`A02` 和 `A04`。三条都属于 P1，只有 A01 进入全条件稳健名单。

- **已经有示例结果**　从项目根目录进入 `05_tests/results/validation52/`，直接看 [52C](#52c) 和[练习题](#练习题)。离线阅读只需打开其中的 `07_validation/report/demo52/report.html`。
- **第一次运行**　在项目根目录从 [52A](#52a) 开始。每个命令单独执行，先读输出，复检通过后再继续。全程 40 条 Pixi 命令，另有一次切换目录。脚本不会启动下一步。
- **想重做**　只把第一条命令末尾和下一条 `cd` 中的 `validation52` 换成新目录名，例如 `lesson02`。内部批次名一直用 `demo52`。不要预建目录。已有输出时先复检，不覆盖或删除旧结果。

[v4.0.0 发布页](https://github.com/zhongpengliu/rice-singlecell-workflow/releases/tag/v4.0.0)提供三份教学附件。`workflow_scenic_v4.0.0_example.html` 可下载到本机查询，`workflow_scenic_v4.0.0_example.pdf` 用于查看图册，`workflow_scenic_v4.0.0_example.zip` 保存完整模拟输入和结果。请将结果包解压到另一个空目录。打开解压后的 `validation52/07_validation/report/demo52/report.html` 即可阅读。自己运行 52A 时应从干净的源码目录开始。

## 需要什么

Linux x86_64，含配套 `pixi.toml`、`pixi.lock` 的本版源码，完成 [Pixi](../../00_environment/README.md)、[base](../../00_environment/03_base.md)、[pySCENIC](../../00_environment/05_pyscenic.md) 和 [R 与 SCopeLoomR](../../00_environment/06_r.md) 的安装和测试。R 需支持 Cairo 和 PNG。已初始化的项目保留原环境。没有安装时按项目首页顺序准备环境即可。

第 52A、45 和 47 步在 [base](../../00_environment/03_base.md) 中读写 bigWig，pyBigWig 0.3.24 及依赖已写入项目锁文件。准备好上述三个环境和 SCopeLoomR 后，40 条命令均可离线运行。无需下载水稻基因组、DAP-seq 原件、单细胞对象或排名库。

在集群上可在交互计算节点逐条执行。也可将任意一条 Pixi 命令单独交给 Slurm，从该命令指定的工作目录提交，确保作业能找到 `pixi`。本次每条 Pixi 命令申请 1 核、4 GB 内存独立测试。新终端需重新进入对应目录。

## 52A

在含 `pixi.toml` 的项目根目录运行[输入生成脚本](52_make_example.py)。它只在 `05_tests/results/` 下创建新目录。序列、峰、信号、表达量和网络均为人工构造。GSE 名称、品种字段和少数 LOC 编号满足原脚本的输入格式，不能当作真实观测。

```bash
pixi run --locked --no-install --offline -e base python -I -B 05_tests/validation/52_make_example.py validation52
```

**只切一次目录。** 从现在到 52C，全部命令都在这个新目录中执行。`../../../` 指向项目根目录，只用于调用源码。下面的 `01_reference/`、`07_validation/` 等都是教学目录的子目录。

```bash
cd 05_tests/results/validation52
```

用[输入复检脚本](check_example_inputs.py)从合成基因组提取正负链序列，读取峰表和全部 bigWig 分段，检查样本、信号和网络。预计输出 `PASS  52A`。

```bash
pixi run --locked --no-install --offline -e base python -I -B ../../../05_tests/validation/check_example_inputs.py
```

| 教学输入 | 到哪里看 | 应看到什么 |
| --- | --- | --- |
| 模拟参考 | `01_reference/tables/`、`01_reference/raw/` | 56 + 2 + 3 + 20 张短实验峰表，另有 1 张 HALO-GST 对照峰表。56 条实验和 4 条对照 bigWig |
| 启动子与 motif | `02_database/promoters/`、`02_database/motif_selection/` | 133 条 2,501 bp 启动子，SIM7、SIM9、SIM10 三个确定性矩阵 |
| 网络 | `04_network/regulons/demo52/members.tsv`、`06_downstream/importance/demo52/tf_target.tsv` | 25 条候选和 1 条自身项。8 个网络 TF，部分靶基因重复出现 |

81 份实验峰表保留第 45 步要求的来源数量和样本布局。大多数文件只有一行峰。47 个有模拟实验的 TF 中仅有 7 个进入这张网络，另有一个网络 TF 没有实验。这里直接提供上游格式所需的字段，练习范围不含第 08–44 步的完整建库和网络推断。

## 52B

用[表达生成脚本](52_make_expression.R)准备模拟 metacell 计数、基因去留表和稀疏归一化矩阵。打开 `03_expression/counts.tsv` 查看原始整数。`SHADOW` 未通过过滤，仍保留其启动子以检验峰顶归属。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla ../../../05_tests/validation/52_make_expression.R
```

独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla ../../../05_tests/validation/check_example_expression.R
```

[表达复检脚本](check_example_expression.R)反算 132 个基因 × 12 个 metacell 的 1,584 个值。通过后再做下一项。

用项目已有的[第 29 步](../../03_expression/docs/29_loom.md)导出 Loom，供第 47 步独立复检读取。第 47 步匹配脚本读取归一化 RDS。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla ../../../03_expression/scripts/29_export_loom.R 03_expression/normalized/demo52 demo52
```

独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla ../../../03_expression/scripts/check_loom.R 03_expression/normalized/demo52 demo52
```

导出器可能提示没有原始 UMI 指标和默认降维坐标。此处使用归一化矩阵，匹配只使用所需的表达信息。以 Loom 复检结论为准，其他错误应先排查。

## 45 · 从区间、峰顶到同板信号

**先完成 52B。** 本节会读取 `03_expression/gene_filter/demo52/gene_filter.tsv`。后面第 47 步还要读 `03_expression/loom/demo52/expression.loom`。保持在 `05_tests/results/validation52/` 下操作。

先按[正式说明](../../07_validation/docs/45_dap_validation.md)区分坐标约定。用已有脚本检查冷响应文件中起点的解释。旧脚本输出中的“当前 MSU7 原件”指当前目录下按该格式命名的参考文件。本练习只比对合成序列。

```bash
pixi run --locked --no-install --offline -e base python -I -B ../../../07_validation/scripts/check_cold_coordinates.py
```

核对峰和启动子交集。在 `07_validation/dap/demo52/edges.tsv` 中比较 A08、A09、A10 的 `status`。

```bash
pixi run --locked --no-install --offline -e base python -I -B ../../../07_validation/scripts/45_validate_dap.py demo52 07_validation/dap/demo52
```

独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla ../../../07_validation/scripts/check_dap_validation.R demo52 07_validation/dap/demo52
```

对有同板阴性对照的样本读入信号。查看 `07_validation/signal/demo52/by_sample.tsv` 中 SIM02 对 A05 和 A11 的均值。

```bash
pixi run --locked --no-install --offline -e base python -I -B ../../../07_validation/scripts/45_control_signal.py 07_validation/dap/demo52 07_validation/signal/demo52
```

独立复检

```bash
pixi run --locked --no-install --offline -e base python -I -B ../../../07_validation/scripts/check_control_signal.py demo52 07_validation/dap/demo52 07_validation/signal/demo52
```

## 46 · 从同板信号到证据分级

按[原分级规则](../../07_validation/docs/46_dap_grades.md)处理。`07_validation/evidence/demo52/graded_edges.tsv` 应有 16 条，P1、P2、P3、P4 分别为 9、3、2、2 条。

```bash
pixi run --locked --no-install --offline -e base python -I -B ../../../07_validation/scripts/46_grade_dap.py demo52 07_validation/evidence/demo52
```

独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla ../../../07_validation/scripts/check_dap_grades.R demo52 07_validation/evidence/demo52
```

## 47 · 匹配背景与随机置换

按[第 47 步](../../07_validation/docs/47_enrichment.md)匹配候选与背景。19 条进入匹配，17 条各得到 4 个背景，2 条保留 `NO_MATCH`。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla ../../../07_validation/scripts/47_match_background.R demo52 07_validation/enrichment/demo52/match
```

独立复检

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B ../../../07_validation/scripts/check_background_match.py demo52 07_validation/enrichment/demo52/match
```

对匹配范围内的候选和背景用同一规则计算峰与信号。

```bash
pixi run --locked --no-install --offline -e base python -I -B ../../../07_validation/scripts/47_score_background.py demo52 07_validation/enrichment/demo52/match 07_validation/enrichment/demo52/score
```

独立复检

```bash
pixi run --locked --no-install --offline -e base python -I -B ../../../07_validation/scripts/check_background_dap.py demo52 07_validation/enrichment/demo52/match 07_validation/enrichment/demo52/score
```

每个 TF 保留正式设置的 10,000 次置换。`07_validation/enrichment/demo52/permute/permutation_counts.tsv` 应有 3 个 TF 共 30,000 行数据。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla ../../../07_validation/scripts/47_permute.R 07_validation/enrichment/demo52/match 07_validation/enrichment/demo52/score 10000 07_validation/enrichment/demo52/permute
```

独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla ../../../07_validation/scripts/check_enrichment.R 07_validation/enrichment/demo52/match 07_validation/enrichment/demo52/score 10000 07_validation/enrichment/demo52/permute
```

## 48 · 同一 motif 能否靠近两个峰顶

按[第 48 步](../../07_validation/docs/48_motif_position.md)扫描 16 组启动子与矩阵，预期有 15 个位点。

```bash
pixi run --locked --no-install --offline -e base python -I -B ../../../07_validation/scripts/48_scan_motifs.py demo52 07_validation/motif_position/demo52/scan
```

独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla ../../../07_validation/scripts/check_motif_sites.R demo52 07_validation/motif_position/demo52/scan
```

查看 `07_validation/motif_position/demo52/position/by_edge.tsv` 的 `max_bp`。比较 A03 的 50 和 A04 的 50.5，保留半碱基精度。

```bash
pixi run --locked --no-install --offline -e base python -I -B ../../../07_validation/scripts/48_summit_positions.py demo52 07_validation/motif_position/demo52/scan 07_validation/motif_position/demo52/position
```

独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla ../../../07_validation/scripts/check_summit_positions.R demo52 07_validation/motif_position/demo52/scan 07_validation/motif_position/demo52/position
```

固定参考峰对后进行位置检验。对比 B02 在上一步与 `centrality/anchors.tsv` 的 `near50`。

```bash
pixi run --locked --no-install --offline -e base python -I -B ../../../07_validation/scripts/48_test_centrality.py demo52 07_validation/motif_position/demo52/position 07_validation/motif_position/demo52/centrality
```

独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla ../../../07_validation/scripts/check_centrality.R demo52 07_validation/motif_position/demo52/scan 07_validation/motif_position/demo52/centrality
```

## 49 · 参数与 TF 构成会改变结论吗

按[第 49 步](../../07_validation/docs/49_robustness.md)比较三个扫描阈值。

```bash
pixi run --locked --no-install --offline -e base python -I -B ../../../07_validation/scripts/49_scan_thresholds.py demo52 07_validation/robustness/demo52/scan
```

独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla ../../../07_validation/scripts/check_scan_thresholds.R demo52 07_validation/robustness/demo52/scan
```

运行 96 种设置。打开 `07_validation/robustness/demo52/grid/stability.tsv`，同时看纳入数 `included`、可评估数 `evaluable` 和命中数 `hits`。

```bash
pixi run --locked --no-install --offline -e base python -I -B ../../../07_validation/scripts/49_parameter_grid.py demo52 07_validation/robustness/demo52/scan 07_validation/robustness/demo52/grid
```

独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla ../../../07_validation/scripts/check_parameter_grid.R demo52 07_validation/robustness/demo52/scan 07_validation/robustness/demo52/grid
```

对其中 48 种固定峰对的设置计算位置期望。

```bash
pixi run --locked --no-install --offline -e base python -I -B ../../../07_validation/scripts/49_fixed_peak_chance.py demo52 07_validation/robustness/demo52/scan 07_validation/robustness/demo52/grid 07_validation/robustness/demo52/chance
```

独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla ../../../07_validation/scripts/check_fixed_peak_chance.R demo52 07_validation/robustness/demo52/scan 07_validation/robustness/demo52/grid 07_validation/robustness/demo52/chance
```

逐个排除 TF，并检查同时排除主要 TF 时的总体结果。

```bash
pixi run --locked --no-install --offline -e base python -I -B ../../../07_validation/scripts/49_leave_tf_out.py demo52 07_validation/robustness/demo52/grid 07_validation/robustness/demo52/chance 07_validation/robustness/demo52/influence
```

独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla ../../../07_validation/scripts/check_leave_tf_out.R demo52 07_validation/robustness/demo52/grid 07_validation/robustness/demo52/chance 07_validation/robustness/demo52/influence
```

## 50 · 逐条整合

按[第 50 步](../../07_validation/docs/50_evidence_integration.md)整合全部 25 条关系。在 `07_validation/integration/demo52/all_edges.tsv` 查 `TF` 和 `target` 两列，不能只用靶基因查询。

```bash
pixi run --locked --no-install --offline -e base python -I -B ../../../07_validation/scripts/50_integrate_evidence.py demo52 07_validation/integration/demo52
```

独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla ../../../07_validation/scripts/check_evidence_integration.R demo52 07_validation/integration/demo52
```

## 51 · 绘图和阅读报告

沿用[第 51 步](../../07_validation/docs/51_validation_report.md)。绘图和生成网页均需 `--demo`，它只切换教学标识和说明。图册 9 页，单图 8 张，各含 PNG、SVG、PDF 三种格式。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla ../../../07_validation/scripts/51_validation_plots.R demo52 07_validation/report/demo52 --demo
```

独立复检

```bash
pixi run --locked --no-install --offline -e base python -I -B ../../../07_validation/scripts/check_validation_report.py demo52 07_validation/report/demo52 --plots-only
```

生成离线中文报告。用浏览器打开 `07_validation/report/demo52/report.html`，可检索稳健名单和下载图册。

```bash
pixi run --locked --no-install --offline -e base python -I -B ../../../07_validation/scripts/51_validation_report.py 07_validation/report/demo52 07_validation/report/demo52/report.html --demo
```

独立复检

```bash
pixi run --locked --no-install --offline -e base python -I -B ../../../07_validation/scripts/check_validation_report.py demo52 07_validation/report/demo52
```

## 52C

用[最终复检脚本](check_example_results.py)读取独立维护的[逐条答案](expected.tsv)，按 TF 与靶基因比对各阶段结果、八份名单和网页明细。它不会调用生成脚本或改写文件。每步自带的复检仍要分别运行，尤其是置换、位置检验和图件复算。

```bash
pixi run --locked --no-install --offline -e base python -I -B ../../../05_tests/validation/check_example_results.py
```

成功时最后一行应为

```text
PASS  52C  SIMULATED  edges 25 assayed 23 supported 16 P1 9 primary 7 robust 4 limited 1
```

25 条候选中有 23 条在实验范围内，16 条有多样本峰顶与同板信号支持，12 条属于 P1 或 P2，其中 9 条 P1，7 条 P1 的共同位点距两个峰顶都不超过 50 bp。最后这 7 条中有 4 条在全部 96 种设置下命中，1 条仅在可评估的 64 种下全部命中，另外 2 条随设置变化。

## 练习题

先在整合表中找原因，再展开答案。表中 `NA` 表示该项不适用或没有可用结果，不能统一填成零。

<details>
<summary>1. A01、A02、A04 都是 P1，为什么去向不同？</summary>

A01 命中 96/96。A02 使用 7 bp 矩阵 SIM7。按本例所有启动子估计的背景，最低可达 P 值约 6.10 × 10⁻⁵，见 `07_validation/motif_position/demo52/scan/matrices.tsv` 的 `min_p`。它高于最严格的 1e−5，所以 32 种设置不可评估，另 64 种均命中。A04 的 10 bp 位点中心落在半碱基处，较远的峰顶距它 50.5 bp，超过 50 bp。A03 恰为 50 bp，计入主名单。

</details>

<details>
<summary>2. A05、A11 与第二块板的对照相比，为什么一个是 P2，另一个没有分级？</summary>

P02 两个对照为 2 和 6，中位数为 4。A05 的第二个样本为 6，超过中位数但只等于最大值。A11 为 4，恰等于中位数，只有第一个样本通过严格大于条件。

</details>

<details>
<summary>3. 没有实验、超出实验范围和没有峰，如何区分？</summary>

DEMO_X → A01 为 NO_ASSAY。DEMO_COLD01 → B04 位于未覆盖的 ChrSy，为 OUT_OF_SCOPE。DEMO_A → A10 在有实验的范围内没有交集，为 NO_OVERLAP。A09 有区间相交但缺少峰顶，另列为 INTERVAL_ONLY。

</details>

<details>
<summary>4. 为什么 B02 换峰对后不再命中，C04 有位点却只有 P3？</summary>

B02 有两组合格峰对。按任意一组判断时能找到近峰顶的共同位点。预先固定时选择峰顶间距较小的另一组，其中没有共同位点。C04 与 SHADOW 共享峰顶位置，无法唯一归属。表达过滤不会消除参考上的重叠。

</details>

<details>
<summary>5. 最后四条是谁？能说明什么？</summary>

DEMO_A → A01、DEMO_B → B01、DEMO_C → C01 和 C02。B01 还演示负链坐标。A02 只在有限可评估名单中。这里的峰和位点是特意安排的，不能用命中比例评价真实网络，也不能把 TF 层面的 q 值当作单条边显著性的证明。96 种条件共用输入，不等于 96 次独立实验。

</details>

## 排查

- 找不到 `../../../07_validation/scripts/` 时先检查当前目录，52A 之后应在 `05_tests/results/validation52/`。可单独解压示例结果浏览。要复检已有示例，请将解压出的 `validation52/` 放在同版源码的 `05_tests/results/` 下，确认目标目录原先不存在，并准备好对应环境。
- 找不到 `pyBigWig` 时回到项目根目录执行 `bash 00_environment/03_test_base.sh`。如果沿用旧版的 65 个包，请另建项目目录，按本版本的锁文件重新安装。
- 复检失败先按报出的文件、TF 和靶基因定位，不改答案来适配结果。更改模拟输入后应另建教学目录并重新推导预期值。离开教学目录后，从项目根目录执行正式流程。
