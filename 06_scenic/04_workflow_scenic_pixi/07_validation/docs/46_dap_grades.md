# 46 · 日本晴 DAP-seq 候选关系的证据分级与筛选

[模块首页](../README.md) · [第 45 步](45_dap_validation.md) · [处理脚本](../scripts/46_grade_dap.py) · [独立复检脚本](../scripts/check_dap_grades.R)

**先看 `priority.tsv` 的 364 条关系。** 若希望保留位置证据一致、同板信号门槛稍宽的关系，使用 `expanded.tsv` 的 521 条。这两份名单有包含关系。所有 628 条关系和分级原因都在 `graded_edges.tsv`。这些数字对应本批 `rice`，脚本会从输入重新确定范围。

## 运行前

在包含 `pixi.toml` 的项目根目录下运行。先通过第 45 步的[峰表复检](45_dap_validation.md#独立复检)和[同板信号复检](45_dap_validation.md#同板信号核对)。同板信号在第 45 步可选，本步必需。第 46 步不下载数据、不调用峰、不回写调控子。

| 用途 | 输入 |
| --- | --- |
| 处理 | `07_validation/dap/rice/` 下的 `assays.tsv`、`edges.tsv`、`hits.tsv` 和 `07_validation/signal/rice/` 下的 `by_sample.tsv`、`by_edge.tsv` |
| 独立复检 | [第 42 步](../../06_downstream/docs/42_importance.md)的 `06_downstream/importance/rice/tf_target.tsv`、[第 18 步](../../02_database/docs/18_promoters.md)的 `02_database/promoters/promoters.bed`、第 09、10 步的三张[实验](../../01_reference/docs/09_GSE299004.md)和[对照清单](../../01_reference/docs/10_GSE299004_controls.md)、`01_reference/raw/GSE299004/narrowPeak/` 中匹配 TF 的原峰文件、同一批 `by_sample.tsv` 和本步六张表 |

第一个参数 `rice` 同时指定上游各模块的运行名，第二个参数是本步输出目录。换批次时改两处。示例使用第 07 步装好的 Pixi 环境，无需新增包。处理和复检分别执行。已有结果可直接复检。

## 处理

```bash
pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/46_grade_dap.py rice 07_validation/evidence/rice
```

看到 `DONE  46` 后检查输出目录。已存在的目录、文件或软链接都会使处理停止。重跑请换到新输出路径，并让复检指向同一路径。

## 独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/check_dap_grades.R rice 07_validation/evidence/rice
```

R 用第 42 步非自身配对重建实验集合，逐个检查 TF、GSM、板号和对照。把原峰的峰顶转成 1 基单点，与**全部**启动子做闭区间连接，再选候选靶基因。它不用第 45 步的命中表、逐边汇总或信号通过标记，也不调用处理脚本。信号从 `by_sample.tsv` 的实验和各对照均值重新判断。原始 bigWig 到均值的核验由第 45 步信号复检负责。

复检按主键逐列比较六张表。正常退出并在最后看到本批摘要才算通过。

```text
PASS  46  assays 19 tested 1878 eligible 628 peak pairs 1481 P1 364 expanded 521
```

## 分级依据

只考察 [GSE299004](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE299004) 中与网络 TF 的 MSU7 编号一致的日本晴实验。不同来源、不同 TF 或不同候选关系的证据不合并。P1–P4 是本项目用来安排核查优先级的条件，GEO 没有给这些关系指定等级。

1. 对同一条 TF–靶基因关系，一个 GSM 必须同时满足两个条件。至少一个峰顶位于靶基因启动子内，且全启动子实验均值严格高于本板阴性对照均值的中位数。至少两个不同 GSM 合格才纳入。一个 GSM 有多个峰仍只算一个样本。
2. 比较不同合格 GSM 的每一对启动子内峰。按 [narrowPeak 格式](https://genome.ucsc.edu/FAQ/FAQformat.html#format12)，峰顶为第 2 列加第 10 列，偏移为 −1 时无可用峰顶。峰和启动子均按 0 基左闭右开区间处理。首尾相接算 0 bp 重叠。
3. 两个峰顶都落在两峰交集内，才算位置相互支持。两者还必须在全部 MSU7 启动子中各自只归属目标启动子，才能进入 P1 或 P2。目标启动子沿用第 18 步 TSS 上游 2,000 bp、下游 500 bp，含 TSS，边界按原 BED。
4. 同一对样本中的**同一对峰**须满足相应等级的所有条件。每条关系只取能达到的最高等级。第三份样本的强信号不能补到另一对峰上。所有信号比较均使用未取整的均值，等于门槛不通过。

| 等级 | 达到该级的最强证据 | 关系数 | 占 628 条 | TF 数 | 靶基因数 |
| --- | --- | ---: | ---: | ---: | ---: |
| P1 | 跨板、峰顶相互支持且均唯一归属，两个实验均高于各自同板对照的最大值 | 364 | 57.96% | 7 | 361 |
| P2 | 位置条件同 P1，均高于各自同板中位数，未找到两个实验都超过最大值的合格峰对 | 157 | 25.00% | 4 | 157 |
| P3 | 有跨板峰重叠，未同时满足相互支持和唯一归属 | 101 | 16.08% | 7 | 100 |
| P4 | 没有合格的跨板重叠峰对 | 6 | 0.96% | 3 | 6 |

例如前两份样本信号都超过最大值，但峰不重叠。第二、三份样本的峰顶相互支持且均唯一，第三份只超过中位数。若没有其他合格峰对，这条关系归 P2。

## 读表和追溯

全部文件在 `07_validation/evidence/rice/`。逐边表主键为 `TF + target`。同一靶基因可对应多个 TF。

| 文件 | 本批行数 | 用法 |
| --- | ---: | --- |
| `by_grade.tsv` | 4 | 分级统计。各级靶基因数有交集，不能直接相加 |
| `by_tf.tsv` | 9 | 按 TF 查看可用 GSM 数 `profiles`、板数 `plates`、第 45 步该来源候选数 `tested`、本步纳入数 `eligible` 和各级计数。含 0 条入选的 TF |
| `graded_edges.tsv` | 628 | 全部纳入关系，7 个 TF、624 个不同靶基因。保留分级原因和启动子坐标 |
| `priority.tsv` | 364 | 仅 P1，7 个 TF、361 个靶基因 |
| `expanded.tsv` | 521 | P1 与 P2 的并集，7 个 TF、518 个靶基因，覆盖本批 82.96% |
| `peak_pairs.tsv` | 1,481 | 逐对原峰的判定，包括同一条关系中等级较低的峰对。按关系及 GSM 对去重后有 740 对 |

- `reason` 记录这条关系达到的最强条件。P1 为 `BOTH_ABOVE_MAX`，P2 为 `NOT_BOTH_ABOVE_MAX`。P3 中 98 条为 `PROMOTER_AMBIGUOUS`，有相互支持的峰顶，但无法同时唯一归属。另 3 条为 `SUMMITS_NOT_RECIPROCAL`。P4 中 6 条为 `NO_PEAK_OVERLAP`，本批没有仅同板的 `SAME_PLATE_ONLY`。
- `supporting_profiles` 是合格 GSM 数，`supporting_gsms` 列出编号，`supporting_above_max` 是其中超过各自对照最大值的样本数。仅据最后一列无法判定 P1。原网络 `importance`、`motif_grade` 只供追溯。
- `peak_pairs` 计原峰组合。后面的 `cross_plate_pairs`、`overlap_pairs`、`reciprocal_pairs`、`unique_pairs`、`strict_pairs` 依次增加跨板、重叠、相互包含峰顶、峰顶均唯一、均超过同板最大值的要求。每列按不同 GSM 对去重，`strict_pairs ≥ 1` 即可进入优先集。
- 在 `peak_pairs.tsv` 中先查同一条边，再看 `pair_grade` 与该边等级一致的行。`s1_` 和 `s2_` 分别是两份样本的编号、板号、原峰数据行号（从 1 开始）、起止位置、峰顶、归属启动子数、实验均值和对照中位数、最大值。用 GSM 查第 45 步 `assays.tsv` 的原件路径和 `by_sample.tsv` 的各对照值。
- `overlap_bp` 是两峰交集长度，`summit_gap_bp` 是两峰顶绝对间距。`cross_plate`、`reciprocal`、`both_unique`、`both_above_max` 分别记录单项条件，1 表示满足。是否同时满足请看同一行的等级。
- `review_sequence=1` 标出 `ChrSy` 或 `ChrUn`。本批 P2 有 1 条在 `ChrSy`，保留待核。仅限 Chr1–Chr12 时优先集仍为 364 条，扩展集为 520 条。

按一个 TF 查看各级数量。

```bash
awk -F '\t' 'NR==1 || $1=="LOC_Os10g40810"' 07_validation/evidence/rice/by_tf.tsv
```

抽查优先表中第一条关系的全部 P1 峰对。换数据后若优先表为空，命令只显示表头。

```bash
awk -F '\t' 'NR==FNR {if (FNR==2) {tf=$1; gene=$2} next} FNR==1 || ($1==tf && $2==gene && $3=="P1")' 07_validation/evidence/rice/priority.tsv 07_validation/evidence/rice/peak_pairs.tsv
```

## 解释范围

- 第 45 步的 19,424 条非自身关系中有 1,878 条匹配 GSE299004。其中 TF `LOC_Os01g18240` 只有一份实验，涉及 333 条关系。剩余 1,545 条具备多样本比较条件。本步纳入 628 条，其中 572 条有两个合格 GSM，56 条有三个。更多可用样本会增加找到合格峰对的机会。不同 TF 的入选比例不宜直接比较。
- 第 45 步的 `shared_region` 和 `unique_summit` 分别描述整条关系。对这 628 条只取两个标志交集会选出 532 条，其中 9 条无法让两个相互支持的峰顶都唯一归属，2 条找不到峰顶相互支持的组合。逐峰复核后这 11 条归 P3。
- 信号是全启动子均值，可能稀释局部峰。同板对照有 3–5 份，最大值受对照数量和极值影响。GSM、板号不同不能直接认定为独立生物学重复。峰和信号来自同一批测序，未计算逐边显著性或 FDR。P3、P4 保留待核，不能当阴性对照。
- 本批 TF–motif 注释均为[第 20 步 C 级](../../02_database/docs/20_motif_selection.md)。本步只增加同一 TF 在候选启动子上的体外结合证据，不能确定结合的是哪个 motif、体内是否结合、调控方向或细胞类型。P1 中 `LOC_Os10g40810` 占 160/364，汇总结果受该 TF 影响较大。

## 提交到 Slurm

以下两条可分别替代直接运行。按服务器要求选择分区和账户，确保计算节点能找到 Pixi。第一次只提交处理，核对作业退出码和输出后，再单独提交复检。

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=4G --time=00:15:00 --output=07_validation/46_grade_%j.out --wrap="pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/46_grade_dap.py rice 07_validation/evidence/rice"
```

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=4G --time=00:15:00 --output=07_validation/46_check_%j.out --wrap="pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/check_dap_grades.R rice 07_validation/evidence/rice"
```

在 `sacct` 确认作业为 `COMPLETED` 且退出码为 `0:0`，对照复检日志末行。第 46 步到此停止。
