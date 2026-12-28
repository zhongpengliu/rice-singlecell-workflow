# 48 · motif 与 DAP-seq 峰顶位置一致性验证

[项目首页](../../README.md) · [模块首页](../README.md) · [第 46 步分级](46_dap_grades.md) · [第 47 步匹配背景](47_enrichment.md)

**预测这条 TF–靶基因关系时用到的 motif，在两个样本的峰里能否找到同一处匹配，而且靠近两个峰顶？** 本步只核对位置，不改动第 46 步的 P1–P4 等级。

本批 628 条关系中，566 条能在一对合格峰内找到同一完整位点，539 条的位点中心到两个峰顶都不超过 50 bp。优先集 P1 中有 **333/364** 条满足后一个条件。若每条 P1 事先只选一对参考峰，命中 **322/364** 条。前者用于逐条查找证据，后者用于比较位置分布，详见[本批结果](#本批结果)。

## 准备输入

在含 `pixi.toml`、`pixi.lock` 的项目根目录执行。使用已安装的 [base 和 r 环境](../../00_environment/07_management.md)。每条命令只执行一项任务。按 **48A 处理 → 48A 复检 → 48B 处理 → 48B 复检 → 48C 处理 → 48C 复检** 逐项手动运行。也可[单独提交到 Slurm](#提交到-slurm)。

- 用 `rice` 指定同一批结果。换批次时同步修改批次名和路径。处理脚本遇到已存在的输出目录会停止，重跑请换新目录。已有结果可直接运行对应复检。
- [第 18 步](../../02_database/docs/18_promoters.md)提供 `02_database/promoters/promoters.fa`、`.bed` 和 `.tsv`。独立复检另读 `01_reference/raw/msu7/osa1_r7.asm.fa.gz`。
- [第 20–23 步](../../02_database/README.md)提供 `02_database/motif_selection/{selected.meme,selected_pairs.tsv}`、`clusterbuster/motifs/*.cb` 和 `cistarget_filtered/motif_annotations.tbl`。请使用同一版正式库。
- [第 34 步](../../04_network/README.md)的 `04_network/regulons/rice/members.tsv` 指明每条边的 motif。[第 46 步](46_dap_grades.md)的 `07_validation/evidence/rice/{graded_edges,peak_pairs}.tsv` 提供等级、原峰和峰顶。48B 复检从[第 45 步](45_dap_validation.md)的 `dap/rice/hits.tsv` 和 `signal/rice/by_sample.tsv` 独立重建峰对。
- 本步使用 [GSE299004](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE299004) 已有结果。无需重新比对读段、调用峰或推断网络。第 47 步检验候选与匹配背景的差别，本步考察峰内位置，因此保留第 46 步全部关系，包括第 47 步未匹配的 1 条 P1 和 1 条 P2。

## 48A 扫描位点

[处理脚本](../scripts/48_scan_motifs.py)按 `TF + target` 逐条取第 34 步的 `motif_grade`。在第 18 步完整启动子内扫描这些矩阵的两个方向。合格位点可以出现在峰外。

```bash
pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/48_scan_motifs.py rice 07_validation/motif_position/rice/scan
```

[独立复检](../scripts/check_motif_sites.R)从原始基因组重取正向序列，用第 21 步的 .cb 除以 1,000 还原矩阵。另从最高分向下计算概率，扫描正向序列与反向互补序列，逐项复核三张表。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/check_motif_sites.R rice 07_validation/motif_position/rice/scan
```

末行应有 `PASS  48A`。查看 `07_validation/motif_position/rice/scan/`。

| 文件 | 读法 |
| --- | --- |
| `matrices.tsv` | 各矩阵的宽度、全启动子 AT/GC 碱基数、背景概率、最高得分的尾概率 `min_p` 和实际可达到的最低合格分数 `cutoff_int`。若最高分也不过线，标记 `UNATTAINABLE` |
| `scans.tsv` | 每条关系的每个矩阵保留一行。`windows` 和 `valid_windows` 分别是起点总数和完全由 A/C/G/T 组成的窗口数。双链只计一个起点。`attainable` 是矩阵能否过线，`sites` 是实际命中数 |
| `sites.tsv` | 一行是一条边、一个矩阵、一个基因组区间。记录方向、整数分数 `score_int` 和单方向上尾概率 `p_site`。同一矩阵同一区间两方向过线取高分方向，平分记 `both`。相近矩阵可命中相同区间 |

**评分约定。** 用全部 55,986 条启动子的 A、C、G、T 估算零阶背景。令 A 和 T 各占 AT 总频率的一半，C 和 G 同理。启动子重叠部分随各自序列计入。每个碱基得分为 `round(100 × log2(矩阵概率 / 背景概率))`，逐位相加。矩阵概率为零时该方向不能命中，不加伪计数。窗口含 N 等未知碱基时两个方向都跳过。

在独立碱基背景下逐列累加整数分数的概率分布，保留分数大于或等于该窗口得分的概率。零概率分支不计入有限分数分布，剩余质量不重归一化。本项目取 **单窗口、单方向名义 P ≤ 0.0001**。这是位点筛选门槛，未对双链、多个起点或多个矩阵校正，不能当成整条关系的 P 值或假发现率。扫描思路可参考 [Grant 等的 FIMO 论文](https://pubmed.ncbi.nlm.nih.gov/21330290/)和 [MEME 格式说明](https://meme-suite.org/meme/doc/meme-format.html)。这里使用项目自有的离散化与背景规则，未调用 FIMO，也未改动 cisTarget 排名。

## 48B 核对同一位点

[处理脚本](../scripts/48_summit_positions.py)逐一检查第 46 步所有峰对。每对峰中的两个 GSM 必须不同。只有**跨板且峰对等级等于该关系最高等级**的峰对参加主统计，其他峰对照常留表。

```bash
pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/48_summit_positions.py rice 07_validation/motif_position/rice/scan 07_validation/motif_position/rice/position
```

[独立复检](../scripts/check_summit_positions.R)从第 45 步重建全部合格样本、原峰组合、等级和原因，再用 1-based 闭区间计算位点包含关系及距离。复检使用通过 48A 核验的位点。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/check_summit_positions.R rice 07_validation/motif_position/rice/scan 07_validation/motif_position/rice/position
```

末行应有 `PASS  48B`。查看 `07_validation/motif_position/rice/position/`。**先读 `by_grade.tsv`，再读 `by_edge.tsv`**。

| 文件 | 读法 |
| --- | --- |
| `by_grade.tsv`、`by_tf.tsv` | 按关系计数。`eligible` 表示有合格峰对，`scannable` 表示至少一个矩阵可评估，`promoter_hit`、`peak_hit`、`shared` 依次表示启动子有位点、合格峰中有位点、两峰共用同一位点 |
| `by_edge.tsv` | 每条关系一行，含 `near25/50/100`、代表位点及峰对、原分级原因 `reason` 和特殊序列标记 `review_sequence`。没有共同位点时代表坐标和距离为 `NA` |
| `by_pair.tsv` | 每对原峰一行。先看 `eligible`，再看共同位点数与 `closest_max_bp`。低等级峰对的命中不能转给高等级峰对 |
| `by_peak.tsv` | 按关系、GSM 和峰行号查单个原峰的位置、峰顶与最近完整位点。`signed_bp` 为位点中心减峰顶，正数表示偏向基因组坐标较大的一侧 |
| `shared_sites.tsv` | 每对峰中所有共同位点。用 `TF + target + s1_gsm + s1_peak_row + s2_gsm + s2_peak_row` 连到 `by_pair.tsv`，用边、矩阵和起点连到 48A。多条记录可来自同一处 DNA |

**坐标和距离。** 位点和峰均为基因组正向的 0-based 左闭右开区间，峰顶是单碱基的 0-based 坐标。第 18 步负链启动子已先反向互补回基因组正向。位点方向相对于基因组正链。位点 `[a,b)` 的中心为 `(a+b−1)/2`。偶数长度保留半个碱基。两峰必须各自完整包含这一个矩阵的同一位点。比较其中心到两峰顶的绝对距离 `d1_bp`、`d2_bp`，取较大值 `max_bp`。

**代表位点。** 在合格峰对的所有共同位点中，取 `max_bp` 最小者。平局取距离和较小者，再按矩阵编号、坐标、方向、样本编号和原峰行号固定顺序。主判据为 `max_bp ≤ 50`。25 和 100 bp 两档只描述阈值变化。例如位点到两峰顶分别为 8 和 50.5 bp，计入 100 bp 档，不能计入 50 bp 档。两峰各有一个不同的近邻位点也不能拼成一次共同命中。

`status` 从上至下取首个符合的条件。

| 标记 | 判定 |
| --- | --- |
| `NO_PAIR` | 无合格跨板峰对 |
| `UNSCANNABLE` | 没有同时具备有效窗口和可达分数门槛的矩阵 |
| `NO_SITE` | 可扫描，但启动子无过线位点 |
| `PROMOTER_ONLY` | 启动子有位点，合格峰没有完整包含 |
| `PEAK_ONLY` | 至少一个合格峰有位点，两峰没有共同完整位点 |
| `SHARED_FAR` | 两峰有共同位点，但至少一侧超过 50 bp |
| `SHARED_50` | 同一完整位点距两个峰顶都不超过 50 bp |

## 48C 检验峰内位置集中

48B 允许在多个峰对里找一处共同命中。峰对越多，命中机会也越多。48C 先不用 motif 信息，给每条 P1、P2 关系固定一对参考峰，问实际峰顶附近的命中数与峰内其他可用位置相比有多少差别。

[处理脚本](../scripts/48_test_centrality.py)读取 48B 的峰对表和共同位点表。若没有 P1 或 P2 关系，此项不适用。

```bash
pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/48_test_centrality.py rice 07_validation/motif_position/rice/position 07_validation/motif_position/rice/centrality
```

[独立复检](../scripts/check_centrality.R)从第 46 步和 **48A 的 scan 目录**重新选峰、核对共同位点。复检不读取 48B。它逐个计算两峰顶到各位点的距离，以未命中数的分布复算概率，用 R 的 `p.adjust` 核对多重校正。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/check_centrality.R rice 07_validation/motif_position/rice/scan 07_validation/motif_position/rice/centrality
```

末行应有 `PASS  48C`。查看 `07_validation/motif_position/rice/centrality/`。

1. **选择参考峰。** 限定与关系最高等级相同的峰对，先选峰顶间距最小者。平局选择两峰和启动子三者交集最长者，再按第一个 GSM、原行号、第二个 GSM、原行号排列。每条关系只用一对，不按 motif 位置重选。
2. **枚举可放置位置。** 固定共同区间内的全部完整位点和两峰顶原始间距 `g`。在交集 `[L,R)` 中，枚举 `L ≤ x < R−g` 的整数位置。只保留 `x`、`x+g` 均唯一归属该启动子的情况，包括真实位置。按共同平移保留先后方向。
3. **计算机会。** 若存在同一个位点中心离两个模拟峰顶都不超过 50 bp，该位置记一次。用 `near_positions / valid_positions` 得到每条边的 `chance`。共同位点缺失时为 0。概率恰为 0 或 1 时 `informative=0`，保留在表内，但改变峰顶位置也不会改变结果。
4. **汇总。** `anchors.tsv` 保留每条关系选定的参考峰、实际命中与上述位置数。`summary.tsv` 中 `near50` 是参考峰命中关系数，`expected` 是各边概率之和，`fold` 是实际数除以期望数。期望为零时倍数为 `NA`。
5. **按 TF 检验。** `by_tf.tsv` 将各条边当作相互独立、成功概率可不同的伯努利试验，用泊松二项分布计算命中数至少达到观察值的单侧概率 `p_upper`。将 P1 和 P1+P2 的全部可检验 TF 一起做 BH 校正，取 `q_BH ≤ 0.05`。全组没有可变机会时 P、q 均为 `NA`。两名单嵌套，不相加，不报告跨 TF 合并 P 值。

这里假设每个可放置位置等可能。实际测序信号形状和峰调用规则可能使峰顶偏向峰中心，不同关系也可能共享样本或相关区域。因此结果只描述在该参照模型下的位置集中程度。统计思路可对照[中心富集研究](https://pubmed.ncbi.nlm.nih.gov/22610855/)。本项目使用成对峰顶和可归属区间，未调用 CentriMo。

## 本批结果

本批数据来自日本晴 MSU7 和 GSE299004。628 条关系涉及 7 个 TF、624 个靶基因，其中 306 条在负链。每条边对应 1–17 个矩阵。53 个不同的 TF–motif 配对均为第 20 步 C 级，其中 52 个为推断，1 个兼有推断和转移。全批 2,721 个扫描组合有 6,771,415 个可能起点，其中 93 个窗口含未知碱基。53 个矩阵都能达到门槛。得到 7,059 条按边和矩阵记录的位点。

### 逐条核对

1,481 对原峰有 982 对跨板且与关系最高等级一致。下表按关系去重，分母包含未命中关系。每一档都要求**同一个完整位点**同时满足两个峰顶的距离限制。

| 等级 | 关系数 | 启动子命中 | 两峰共享 | ≤25 bp | ≤50 bp | ≤100 bp | 50 bp 占比 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| P1 | 364 | 360 | 341 | 286 | 333 | 340 | 91.48% |
| P2 | 157 | 153 | 134 | 99 | 126 | 133 | 80.25% |
| P3 | 101 | 99 | 91 | 72 | 80 | 85 | 79.21% |
| P4 | 6 | 6 | 0 | 0 | 0 | 0 | 0.00% |
| P1+P2 | 521 | 513 | 475 | 385 | 459 | 473 | 88.10% |
| 全部 | 628 | 618 | 566 | 457 | 539 | 558 | 85.83% |

- 539 条关系涉及 536 个不同靶基因。未达到主判据的 89 条中，27 条有共同位点但距离偏远，11 条在峰内有位点却无共同位点，41 条仅在启动子其他位置命中，10 条无过线位点。
- P3 中的 80 条近峰顶命中均涉及启动子归属歧义。P2 中有 1 条命中位于 `ChrSy`，保留 `review_sequence=1`。只查看常规染色体时，P1+P2 为 458/520。P1 不受影响。
- 多个相近矩阵可命中同一处 DNA。1,758 行 `by_peak.tsv` 按关系保留原峰，按 GSM 和行号去重后有 1,750 个原峰。9,059 行 `shared_sites.tsv` 包含所有等级峰对，不能作为独立实验数。

### 固定参考峰

| 名单 | 关系数 | 有共同位点 | 可随峰顶位置改变 | 实际 ≤50 bp | 模型期望 | 实际 / 期望 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| P1 | 364 | 334 | 324 | 322 | 170.40 | 1.89 |
| P1+P2 | 521 | 464 | 450 | 442 | 248.45 | 1.78 |

两份名单共 14 项按 TF 的检验，各有相同的 5/7 个 TF 满足 BH 阈值。`LOC_Os02g33430` 和 `LOC_Os08g44050` 均未通过，后者在两个名单中都只有 2 条关系。不能由某个 TF 的总体结果推断每条边均有统计显著性。

### 查询示例

查看 P1 中两个峰顶均在 50 bp 以内的记录。第 14 列为 `near50`。

```bash
awk -F '\t' 'NR==1 || ($3=="P1" && $14==1)' 07_validation/motif_position/rice/position/by_edge.tsv
```

查看 P1 或 P2 中位于常规染色体且满足 50 bp 的记录。第 29 列为 `review_sequence`。两条命令都只打印，不写文件。

```bash
awk -F '\t' 'NR==1 || (($3=="P1" || $3=="P2") && $14==1 && $29==0)' 07_validation/motif_position/rice/position/by_edge.tsv
```

**解释边界。** 本步复用建立网络时用过的 motif、启动子和筛选过的体外结合峰。位置吻合为候选位点提供支持，无法单独证明该 TF 在体内结合、调控方向、细胞类型特异性或靶基因的唯一归属。未命中也不能排除远端元件、其他序列偏好或阈值的影响。

## 提交到 Slurm

以下六条与前面的直接运行命令一一对应，只选择一种方式。按所在集群要求补充账户和分区。每次只提交一项，检查作业状态为 `COMPLETED`、退出码为 `0:0` 和对应日志中的 `DONE` 或 `PASS`，再手动选择下一项。处理作业依次写入全新的 `scan/`、`position/`、`centrality/` 目录。

**48A 处理**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=6G --time=00:30:00 --output=07_validation/48_A_run_%j.out --wrap="pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/48_scan_motifs.py rice 07_validation/motif_position/rice/scan"
```

**48A 复检**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=6G --time=00:30:00 --output=07_validation/48_A_check_%j.out --wrap="pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/check_motif_sites.R rice 07_validation/motif_position/rice/scan"
```

**48B 处理**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=6G --time=00:30:00 --output=07_validation/48_B_run_%j.out --wrap="pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/48_summit_positions.py rice 07_validation/motif_position/rice/scan 07_validation/motif_position/rice/position"
```

**48B 复检**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=6G --time=00:30:00 --output=07_validation/48_B_check_%j.out --wrap="pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/check_summit_positions.R rice 07_validation/motif_position/rice/scan 07_validation/motif_position/rice/position"
```

**48C 处理**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=6G --time=00:30:00 --output=07_validation/48_C_run_%j.out --wrap="pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/48_test_centrality.py rice 07_validation/motif_position/rice/position 07_validation/motif_position/rice/centrality"
```

**48C 复检**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=6G --time=00:30:00 --output=07_validation/48_C_check_%j.out --wrap="pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/check_centrality.R rice 07_validation/motif_position/rice/scan 07_validation/motif_position/rice/centrality"
```

第 48 步到此停止。各脚本均不自动提交下一项。
