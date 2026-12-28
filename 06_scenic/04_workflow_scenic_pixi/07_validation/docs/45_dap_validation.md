# 45 · 用日本晴 DAP-seq 核对候选 TF–靶基因

[模块首页](../README.md) · [项目首页](../../README.md) · [逐边处理](../scripts/45_validate_dap.py) · [独立复检](../scripts/check_dap_validation.R)

本步固定已推断的网络和已发表的峰，检查同一个 TF 的峰与其候选靶基因启动子的关系。**不会调节 cisTarget 参数、重新调用峰或回写调控子。** 主验证用 GSE299004。冷响应结果独立列出，保留不能评估的每一条关系。

## 输入

进入含 `pixi.toml` 的根目录。示例运行名为 `rice`，同一批次的第 27、34、42 步目录名必须相同。分析另一批数据时替换下列命令中的运行名和输出路径。正式输出目录由处理脚本创建，存在时停止。若上次未完成，请检查原因后换新目录。

| 来源 | 所需材料 |
| --- | --- |
| [第 09 步](../../01_reference/docs/09_GSE299004.md)及[第 10 步](../../01_reference/docs/10_GSE299004_controls.md) | 56 份 narrowPeak 和仓库中的样本、板号及同板对照清单。只有信号核对才需要 bigWig |
| [第 12 步](../../01_reference/docs/12_GSE266156.md) | 两份 OsWRKY11 与 GFP-Halo 比较的 MACS 峰表 |
| [第 13 步](../../01_reference/docs/13_GSE207402.md) | 三份 GEM 实验峰表及独立的 HALO-GST 对照峰表 |
| [第 14 步](../../01_reference/docs/14_rice_cold_regulome.md) | 仅 `this_study/` 的 20 张新测分表。合并原表及三个复用 TF 不再次计入 |
| [第 16 步](../../02_database/docs/16_msu7_annotation.md)、[第 17 步](../../02_database/docs/17_tf_ids.md)、[第 18 步](../../02_database/docs/18_promoters.md) | `02_database/gene_annotation/chrom.sizes`、`tf_mapping/tf_id_map.tsv`、`promoters/promoters.tsv`、`promoters/promoters.bed` |
| [第 27 步](../../03_expression/docs/27_gene_filter.md) | `03_expression/gene_filter/rice/gene_filter.tsv`，以 `keep=TRUE` 定义表达背景 |
| [第 34 步](../../04_network/docs/34_regulons.md)、[第 42 步](../../06_downstream/docs/42_importance.md) | `04_network/regulons/rice/members.tsv` 和 `06_downstream/importance/rice/tf_target.tsv`，按 TF 与 target 两列精确匹配 |

先通过相应的上游复检。清单和原件必须来自同一版。此版固定 47 个实验 TF、81 份实验峰表和 1 份 HALO-GST 对照峰表。混用不同清单、缺少文件或来源映射不一致时，请回到对应步骤核对。若以后添加研究，需要同时更新处理、复检和可比范围，不能把缺文件解释成没有结合。

## 冷响应坐标

仅在有 [MSU7 未掩蔽组装](../../01_reference/docs/08_reference.md)和冷响应分表时运行。每批新峰表在解释坐标之前，先运行一次[坐标复检](../scripts/check_cold_coordinates.py)。

```bash
pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/check_cold_coordinates.py
```

本批作者分表虽以 `.bed.gz` 结尾，第 7 列的定位与**起点从 1 开始、终点包含**一致。在 MSU7 正向序列上，以 `start - 1 + offset` 作为 Python 的切片起点，548,649 个已报告片段全部还原。直接以 `start + offset` 取序列则为 0 个。有 601 个片段从区间首位开始，802 个恰好覆盖末位。这是对当前文件与组装的一致性核对，不能推广到普通 BED。正式计算另按普通 BED 解释起点比较每条候选的交集，记录在 `cold_bed_alt`。

## 处理

用 [base 环境](../../00_environment/03_base.md)运行。输入的两张关系表必须按键一一匹配，允许行序不同。检查自身标记及边权后只去掉 `TF == target` 的自身项，不按 GMT 大小、活性是否恒定、相关性、TF 家族或边权再筛。

```bash
pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/45_validate_dap.py rice 07_validation/dap/rice
```

成功时显示 `DONE  45`。先读 `07_validation/dap/rice/by_source.tsv`，再按需读下列文件。处理完成后自动停止。

| 文件 | 一行表示什么 |
| --- | --- |
| `assays.tsv` | 一份正向峰表。包括来源、TF、GSM 或合并表编号、实验板、阴性对照编号、原相对路径和该 TF 的网络边数。多份实验里的边数不可相加 |
| `by_source.tsv` | 一个来源的网络 TF 数、候选数、可测数及互斥状态计数。来源 `NA` 表示本批四项研究中没有对应实验 |
| `by_tf.tsv` | 一个网络 TF 的覆盖、命中、背景与检验结果。只含自身项的集合不贡献候选边 |
| `edges.tsv` | 一条非自身 TF–靶基因关系。保留第 42 步的 `importance` 和 `motif_grade`。后者描述原推断所用的 motif，DAP 命中不改动原等级 |
| `hits.tsv` | 一条候选关系和一条原峰记录的交集。同一峰可分配给多个重叠启动子。按 `sample_id` 和 `peak_row` 回查原文件，第 1 行指第一条数据，不含列名 |

## 独立复检

用 [r 环境](../../00_environment/06_r.md)运行。脚本只读取文件。处理使用 Python 的区间起点索引，复检使用第 18 步 BED、R 的 `data.table::foverlaps` 和从 1 开始的闭区间。复检从第 34 步重建成员，依次核对原始样本、每个峰、每条候选、TF 统计和来源汇总。使用超几何分布上尾与 `p.adjust` 独立计算统计值。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/check_dap_validation.R rice 07_validation/dap/rice
```

本批末行应显示 `PASS  45  edges 19424 tested 1999 summits 1022 cold 95 peak-edge rows 2641`。换数据后数值会变化。复检按主键匹配，每列都检查，概率按相对误差比较。若提示某列不一致，请查输入批次、峰表文件名、坐标及是否手工改过表。

## 怎样解读每条关系

所有窗口沿用第 18 步 TSS 上游 2,000 bp 至下游 500 bp，包含 TSS，完整窗口为 2,501 bp。染色体末端按实际范围截断。输出的 `start0`、`end0` 均为从 0 开始、右端不含。两区间至少共享 1 bp 才算相交，刚好首尾相接不计。无峰顶时不以峰中心替代。

| `status` | 判定方法 |
| --- | --- |
| `SUMMIT_MULTI` | 至少两个不同 GSM 各自有峰顶落在同一启动子。多个峰顶属于同一个样本时只算一份 |
| `SUMMIT_ONE` | 只有一个 GSM 命中。结合 `profiles` 区分只有一份实验和多份实验仅一份命中 |
| `INTERVAL_ONLY` | 有峰区间相交，但峰顶未落入或没有报告峰顶，不计入主命中 |
| `NO_OVERLAP` | 同 TF 有可比实验，没有合格峰相交。不能据此排除体内调控或远端调控 |
| `COLD_OVERLAP` | 冷响应合并表区间相交。原件没有可直接核实的逐样本峰顶，不能升级为多样本支持 |
| `NO_ASSAY` | 没有这个 TF 的日本晴实验。相关计数留为 `NA` |
| `OUT_OF_SCOPE` | 有实验但该靶基因所在序列不在本步采用的可比范围，相关计数留为 `NA` |

- `profiles` 是对应的正向表数，`overlap_profiles` 与 `summit_profiles` 分别按相交和峰顶落入统计不同样本数。冷响应每 TF 只有一张合并表。
- `shared_region=1` 表示至少两个不同样本都有峰顶落入，并且这两个峰的区间也相交。不同样本不必然等于独立生物学重复。
- `unique_summit=1` 表示至少一个落入的峰顶只落在一个 MSU7 启动子内。比较范围为全部第 18 步启动子。该标记不能证明唯一受调控靶点。
- `hits.tsv` 中 `overlap_bp` 为交集长度，`summit0` 是峰顶的从 0 开始的基因组位置。`signed_distance` 按转录方向计算，负数在 TSS 上游，正数在下游。`promoters_at_summit` 为覆盖该峰顶的启动子数，包括未通过表达过滤的基因。
- `halo_overlap` 只标记 GSE207402 里同一启动子是否也有 HALO-GST 峰，不自动扣除。`cold_bed_alt` 只用于比较普通 BED 解释下的冷响应区间交集。

## 研究和对照

- **主验证**使用 [GSE299004](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE299004)。[样本原始说明](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE299004&targ=gsm&form=text&view=full)记录 MSU v7.0，MACS3 已用同板合并的阴性对照。[narrowPeak](https://genome.ucsc.edu/FAQ/FAQformat.html#format12) 的第十列从 0 开始，峰顶为 `start0 + offset`。保留作者提供的峰，允许 `-1` 表示没有峰顶。14 条参考序列包含 ChrUn 和 ChrSy，后两者须留意定位不确定性。
- [GSE266156](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE266156) 的两份 OsWRKY11 表已与 GFP-Halo 比较。按 [MACS XLS](https://macs3-project.github.io/MACS/docs/callpeakxls.html) 将起点与绝对峰顶各减 1。由于原表包含超阈值记录，如有该 TF 的候选边，只用第九列换算后 q ≤ 0.05 的行。
- [GSE207402](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE207402) 保留作者 withNeg 峰和对照标记。该研究亦是[三个已收录矩阵](../../01_reference/docs/08_rice_experiments.md)的来源。即使今后网络出现对应 TF，也应检查同源性，不算独立于原 motif 的验证。
- [冷响应研究](https://www.maxapress.com/article/doi/10.48130/tp-0026-0034)保留有两个重复支持或含代表 motif 的峰。20 份新测 TF 合并表只能补充区间证据。除 GSE299004 外，本流程对其余来源保守限用 Chr1–Chr12。所有研究均按 TF 基因座对应，未确认转录本特异性。

本批主验证所用的峰未用于构建 cisTarget 排名或选择候选边。配对按 TF 原样匹配，不把 JASPAR 的 G1 在拟南芥 DNA 上的实验当作日本晴证据。这里的独立性指外部实验与本批建库和表达推断分开，不能据此假设所有实验、基因或启动子相互统计独立。

## 背景与富集

`by_tf.tsv` 中，GEO 研究按至少一份样本峰顶落入计一次命中，冷响应组按区间相交。每个 TF 使用同批第 27 步保留且位于可比序列上的基因，去掉 TF 自身，再剔除该 TF 的候选靶基因，作为 `other_genes`。背景不要求 GRN 权重大于零。

- `rate = hits / tested`，`other_rate = other_hits / other_genes`。`fold` 为两者之比。无适用分母时留空值标记 `NA`。
- 固定候选数和总命中数，按[单侧 Fisher 精确检验](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.fisher_exact.html)的超几何上尾计算 `p_greater`。每项研究内按有可测候选及背景的 TF 做 [BH 多重检验校正](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/p.adjust.html)，得到 `q_BH`。
- 结果用于探索。背景没有逐基因匹配 GC、表达强度、重复序列和可比对性。启动子可重叠，motif 筛选也会影响候选分布。统计量不能解释为单条边的显著性或网络准确率。

## 同板信号核对

可选。先通过峰表复检，并完成[第 09 步信号轨道](../../01_reference/docs/09_GSE299004.md)与[第 10 步阴性对照](../../01_reference/docs/10_GSE299004_controls.md)的原件复检。只对网络中有 GSE299004 匹配的 TF 读取实验轨道及同板对照。无重叠 TF 时跳过本项。信号不修改前面五张结果表。

本版在 [base 环境](../../00_environment/03_base.md)中锁定 [pyBigWig 0.3.24](https://anaconda.org/bioconda/pybigwig) 和依赖。先完成第 03 步安装和测试。以下两条命令共用该环境，可在计算节点离线执行。

用[信号处理脚本](../scripts/45_control_signal.py)逐碱基读取原实验板上的 RPGC 归一化 bigWig。

```bash
pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/45_control_signal.py 07_validation/dap/rice 07_validation/signal/rice
```

用[信号复检脚本](../scripts/check_control_signal.py)从第 34 步及第 09、10 步的独立清单重建样本组合，按 [bigWig 分段](https://github.com/deeptools/pyBigWig)与 BED 的交集长度加权复算全窗口均值。两种读法都保留真实的零，遇到缺测不自动填零。

```bash
pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/check_control_signal.py rice 07_validation/dap/rice 07_validation/signal/rice
```

本批复检显示 `PASS  45  tracks 39 edges 1878 sample-edge rows 3642`。

| 相对 `07_validation/signal/rice/` 的文件 | 用途 |
| --- | --- |
| `by_sample.tsv` | 一行是一个 TF–靶基因与一个 GSM。列出实验板、峰顶命中与否、全启动子均值、同板对照编号及对应均值、中位数与最大值。两个“高于”标志均用严格大于 |
| `by_edge.tsv` | 用同一组键回到候选关系。分别统计高于对照中位数和最大值的样本数。`summit_above_median_profiles` 只计同一个 GSM 同时满足峰顶命中、平均信号高于对照中位数的情况 |

全启动子均值容易稀释窄峰，不用于否定局部峰，也不用来补成没有峰的命中。原峰和信号来自同一次测序，同板多个实验还可共享背景。不要将它们相加当作更多独立验证。

## 提交到 Slurm

以下命令可替代直接运行。按集群规定补充分区与账户，确保计算节点能找到 `pixi`。资源量是示例。每次独立提交一条，检查退出码和日志后再决定是否提交另一项。输出目录已存在时，选复检命令或换目录。

**坐标核对**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=5G --time=00:30:00 --output=07_validation/45_coord_%j.out --wrap="pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/check_cold_coordinates.py"
```

**峰表处理**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=4G --time=00:30:00 --output=07_validation/45_build_%j.out --wrap="pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/45_validate_dap.py rice 07_validation/dap/rice"
```

**独立复检**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=8G --time=00:30:00 --output=07_validation/45_check_%j.out --wrap="pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/check_dap_validation.R rice 07_validation/dap/rice"
```

**同板信号核对**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=4G --time=00:30:00 --output=07_validation/45_sig_%j.out --wrap="pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/45_control_signal.py 07_validation/dap/rice 07_validation/signal/rice"
```

**同板信号独立复检**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=4G --time=00:30:00 --output=07_validation/45_sigchk_%j.out --wrap="pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/check_control_signal.py rice 07_validation/dap/rice 07_validation/signal/rice"
```

请同时检查 `sacct` 里的退出状态和日志末行。处理日志中的 `DONE` 只表示输出已生成，复检的 `PASS` 表示该次核算通过。输出未完整生成时保留现场，换新目录独立处理。第 45 步到此结束。
