# 50 · 多层证据整合与最终验收

[项目首页](../../README.md) · [验证模块](../README.md) · [处理脚本](../scripts/50_integrate_evidence.py) · [独立复检](../scripts/check_evidence_integration.R)

**一行对应一个 TF 与一个靶基因。** 从第 42 步全部非自身关系出发，按 `TF` 和 `target` 两列连接第 45–49 步，保留没有实验、没有命中、未匹配背景和部分参数无法评估的记录。沿用原分级与门槛，不新增综合评分。

本批 `rice` 的 19,424 条关系中，1,999 条有可比实验。P1 的 333 条近峰顶命中里，**187 条在 96 种设置下全部命中**，另有 4 条只能评估 64 种，单独保留。初次查看先打开 `summary.tsv`，再到 `by_tf.tsv` 看各 TF 的贡献。

## 运行

在含 `pixi.toml`、`pixi.lock` 的项目根目录，使用已安装的 [base 和 r 环境](../../00_environment/07_management.md)。先核对[输入清单](#输入清单)，确认来自同一批已复检的数据。示例使用批次名 `rice`。换批次时同时更改名称与输出路径。

**处理**只写入一个新目录。已有结果可直接复检。需要重算时换用新目录，后续复检和查询也使用该目录。不要先手动创建输出目录。

```bash
pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/50_integrate_evidence.py rice 07_validation/integration/rice
```

成功时末尾显示 `DONE  50` 及结果路径。处理结束后再单独运行**只读复检**。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/check_evidence_integration.R rice 07_validation/integration/rice
```

检查退出码为零、十张表均有 `OK`，末行包含 `PASS  50`。本批应看到以下摘要，换批次后数量可变化。

```text
PASS  50  TFs 140 edges 19424 robust 187 limited 4
```

复检失败时按报错的表名和列名核对上游批次。处理若中途中断，保留现场并改用新目录。两条命令相互独立，也可[分别交给 Slurm](#提交到-slurm)。

## 输出和选择

全部文件都在 `07_validation/integration/rice/`。八份关系表共用 52 列，以 `TF` 和 `target` 联合去重。同一靶基因可以有多个 TF，不能只按基因名合并。

| 文件 | 本批行数 | 如何使用 |
| --- | ---: | --- |
| `summary.tsv` | 18 | 每项的关系数、不同 TF 数和不同靶基因数 |
| `by_tf.tsv` | 140 | 每个 TF 一行，统计覆盖、入选数和两项 P1 检验 |
| `all_edges.tsv` | 19,424 | 19,469 条成员记录剔除 45 条自身项后得到的完整名单 |
| `assayed_edges.tsv` | 1,999 | 有可比实验，含实测未命中。排除 `NO_ASSAY` 和 `OUT_OF_SCOPE` |
| `supported_edges.tsv` | 628 | 至少两个实验样本各自有启动子内峰顶且信号高于同板中位数。保留 P1–P4 |
| `expanded_edges.tsv` | 521 | P1 与 P2 合集。两个峰顶互相支持、跨板且各自只归属该启动子 |
| `priority_edges.tsv` | 364 | P1。对应峰对的两个样本均高于各自同板最高对照 |
| `motif_supported_edges.tsv` | 333 | P1 中同一完整位点距两个峰顶均不超过 50 bp，使用第 48 步原始判据 |
| `robust_edges.tsv` | 187 | 上一行名单中纳入、可评估、命中均为 96 的关系 |
| `limited_edges.tsv` | 4 | 同一主名单中纳入 96、可评估 64、命中 64 的关系。与 187 条分开 |

**名单有包含关系，不能累加。** 187 条与 4 条都来自 333 条。常规染色体上的 P2 即使达到 48/48，也没有参加最高对照门槛的比较。ChrSy 和 ChrUn 只参加包含全部参考序列的设置。

## 输入清单

仅需下列 17 份上游 TSV。除了第 42 步，路径都相对于 `07_validation/`。不同步骤分别复检。第 50 步不读取原始测序文件，也不会启动前面的任务。

| 来源 | 目录与文件 |
| --- | --- |
| [42 网络](../../06_downstream/docs/42_importance.md) | 项目根目录下的 `06_downstream/importance/rice/tf_target.tsv` |
| [45 峰和信号](45_dap_validation.md) | `dap/rice/` 的 `assays.tsv`、`edges.tsv`、`hits.tsv` 和 `signal/rice/` 的 `by_edge.tsv`、`by_sample.tsv` |
| [46 证据](46_dap_grades.md) | `evidence/rice/` 的 `graded_edges.tsv`、`peak_pairs.tsv` |
| [47 匹配和置换](47_enrichment.md) | `enrichment/rice/` 的 `match/matches.tsv`、`permute/pairs.tsv`、`permute/by_tf.tsv` |
| [48 峰顶位置](48_motif_position.md) | `motif_position/rice/` 的 `position/by_edge.tsv`、`position/shared_sites.tsv`、`centrality/anchors.tsv`、`centrality/by_tf.tsv` |
| [49 稳健性](49_robustness.md) | `robustness/rice/grid/` 的 `stability.tsv`、`by_edge.tsv` |

## 如何读一条关系

`NA` 表示该字段不适用、不可估算或缺少相应证据。实际计数为零时保留 `0`。所有区间用 MSU7 正向坐标，起点从 0 开始，终点不包含。

| 列号 | 字段与含义 |
| --- | --- |
| 1–7 | `TF`、`target`、`regulon`、ctx 成员权重 `weight`、原 GRN 的 `importance`、`in_gmt` 和全部 `motif_grade` 配对。保留原始的矩阵编号与证据等级 |
| 8–12 | `source` 和目标启动子的 `chrom`、`start0`、`end0`、`strand` |
| 13–19 | 实验表数 `profiles`、区间相交与峰顶命中的样本数、跨样本峰是否重叠、是否存在唯一归属峰顶、`dap_status`。ChrSy 或 ChrUn 标为 `review_sequence=1` |
| 20–22 | 高于同板中位数、高于同板最大值、同时具有启动子内峰顶并高于中位数的样本数。比较均用严格大于 |
| 23–26 | `grade`、`reason` 来自第 46 步，`supporting_gsms` 列出支持样本，`supporting_above_max` 记录有峰顶且超过同板最高值的数量。分级依赖同一对峰，不能只看样本数量 |
| 27–28 | `match_status` 与 `controls` 对应第 47 步匹配到的背景基因数。无合格背景为 `NO_MATCH`，背景已用完为 `USED_UP`，未进入匹配为 `NA` |
| 29–35 | `position_status`、`near50`、`max_bp` 和代表位点的 `motif_id`、起止坐标及方向。原始门槛为单窗口、单方向名义 P ≤ 1e−4 |
| 36–42 | 代表位点所对应的两个 GSM 和原峰行号，`d1_bp`、`d2_bp` 为绝对距离，`max_bp` 取较大者。`fixed_near50` 单独记录预先固定峰对后的结果，两种选峰方式可以不同 |
| 43–47 | `included`、`evaluable`、`hits` 是纳入、可评估和命中的设置数。`primary_hit=1` 对应 333 条 P1 主名单。`stability_flag` 分为 `ALL_96`、`LIMITED_64` 和 `OTHER`。未进入第 49 步参数比较的关系标为 `NA` |
| 48–52 | `tf_bg_p1_fold`、`tf_bg_p1_q_BH` 为匹配背景倍数和校正值。`tf_pos_p1_fold`、`tf_pos_p1_q_BH`、`tf_pos_p1_pass` 为固定峰对位置倍数、校正值和通过标记 |

**最后五列属于 TF。** 同一个 TF 的这些值重复显示在它的所有关系上，包括未进入相应检验的关系。应在 `by_tf.tsv` 统计 TF 数量。第 47 步按原 4 项指标共同校正，要求 q < 0.05 且观察值高于背景期望。背景期望为零时倍数记 `NA`，仍可能有有效的 q。第 48 步对 P1 和 P1+P2 两套名单的可检验 TF 共同校正，P1 位置检验 q ≤ 0.05 标为 1，未过线为 0，无法检验为 `NA`。

## 本批验收结果

- **覆盖。** 17,425 条没有匹配实验，0 条超出可比范围。1,999 条有可比实验，其中 849 条未见相交、33 条仅区间相交、282 条单样本峰顶、740 条多样本峰顶、95 条冷响应区间相交。冷响应为合并表，单独解释。
- **背景。** 1,545 条具备跨板比较条件，1,541 条进入匹配检验。其余 4 条含 1 条 P1，仍保留其结合与位置证据。匹配组里 363 条 P1，相对背景期望为 3.75 倍，7/8 个 TF 达到原检验标准。
- **位置。** 364 条 P1 中，任一合格峰对命中 333 条，预先固定峰对后命中 322 条，位置期望 170.40 条。5/7 个 TF 通过位置检验。187 条稳健关系中有 11 条来自另两个 TF，已保留并标记为 0。
- **稳健性。** 187 条涉及 7 个 TF、187 个不同靶基因。数量最多的两个 TF 合计 127 条。另 4 条在最严的 1e−5 档无法评估，均来自 `LOC_Os10g40810`。

Python 按联合主键核对各层应有的范围。R 复检从实验清单和逐峰交集重查覆盖，按样本信号和峰对条件重建分级，用第 47 步匹配表找原候选，从共同位点重选代表位置，再按逐档距离复算四个半径的命中次数。两项 BH 校正均从原检验 P 值复算。最后按主键逐列核对全部十张表。原始比对、峰调用、网络推断和上游模型仍需各自的检查。

这些结果支持对体外结合候选排序。96 种设置复用同一批数据，不能换算成单条关系成立的概率。628 条关系用到的 TF–motif 配对仍属[第 20 步 C 级](../../02_database/docs/20_motif_selection.md)。体内结合、调控方向和细胞类型特异性仍待其他证据验证。

## 查询示例

按 TF 统计 187 条稳健关系中的贡献数，预期 7 行。

```bash
awk -F '\t' 'NR > 1 {print $1}' 07_validation/integration/rice/robust_edges.tsv | LC_ALL=C sort | uniq -c | sort -nr
```

查看稳健名单中所属 TF 的位置检验未通过的关系，预期 11 条加表头。

```bash
awk -F '\t' 'NR == 1 || $52 == "0" {print $1, $2, $51, $52}' 07_validation/integration/rice/robust_edges.tsv
```

在总表里查有匹配资格但没有匹配到背景的候选，预期 4 条加表头。

```bash
awk -F '\t' 'NR == 1 || $27 == "NO_MATCH" || $27 == "USED_UP" {print $1, $2, $23, $27, $28}' 07_validation/integration/rice/all_edges.tsv
```

## 提交到 Slurm

使用集群时，可用下面两条分别代替前面的直接运行命令。按所在服务器要求指定账户、分区，保证计算节点能找到 Pixi。先提交处理。

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=4G --time=00:15:00 --output=07_validation/50_run_%j.out --wrap="pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/50_integrate_evidence.py rice 07_validation/integration/rice"
```

确认作业为 `COMPLETED`、退出码为 `0:0` 且日志有 `DONE  50` 后，单独提交复检。已有结果时只提交这一项。

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=4G --time=00:15:00 --output=07_validation/50_check_%j.out --wrap="pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/check_evidence_integration.R rice 07_validation/integration/rice"
```

确认复检也正常退出并有 `PASS  50` 后，到此停止。
