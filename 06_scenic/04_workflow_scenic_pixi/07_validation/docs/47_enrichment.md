# 47 · 匹配背景与随机置换富集验证

[项目首页](../../README.md) · [模块首页](../README.md) · [45 峰顶和信号](45_dap_validation.md) · [46 证据分级](46_dap_grades.md)

**同一个 TF 的 SCENIC 候选靶基因，是否比表达和启动子特征相近的其他基因更常获得 DAP-seq 支持？** 本步先固定匹配组，再用相同的峰和信号条件评估两组，最后在每个匹配组内随机分配候选标签。检验单位是一个 TF 的一组候选关系。

本批 1,545 条候选中有 1,541 条找到背景。可匹配候选中有 363 条 P1，按每组背景命中比例计算的预期为 96.83 条，实际命中为该预期的 3.75 倍。8 个 TF 中有 7 个在 P1 上通过本步的单侧检验和 BH 校正。先读 [本批结果](#本批结果)，再查每个 TF 的明细。

## 输入与运行顺序

在含 `pixi.toml` 的根目录运行。用下面的 `rice` 指定同一批上游结果。换数据时同时替换运行名和路径。所有命令各自独立，手动选择一条运行。处理完成后再单独复检，复检只读。已有结果时直接选复检命令。重跑请指定新的输出路径，并在后续命令中指向相同路径。

| 环节 | 所需文件和准备工作 |
| --- | --- |
| 47A 匹配 | [09 实验清单](../../01_reference/docs/09_GSE299004.md)、[15 重复序列组](../../01_reference/docs/15_msu7_models_repeats.md)中的 GFF3、[18 启动子](../../02_database/docs/18_promoters.md) BED 和 FASTA、[27 基因过滤](../../03_expression/docs/27_gene_filter.md)的 `gene_filter.tsv`、[28 归一化](../../03_expression/docs/28_normalization.md)的 `log1p_cp10k.rds`、[42 候选关系](../../06_downstream/docs/42_importance.md)的 `tf_target.tsv` |
| 47A 复检 | 另用[08 基因组](../../01_reference/docs/08_reference.md)未掩蔽 FASTA、[29 表达矩阵](../../03_expression/docs/29_loom.md)的 `expression.loom` 和第 45 步 `assays.tsv`、`edges.tsv` |
| 47B 打分和复检 | 已复检的 47A 匹配表，第 09 步原始 narrowPeak、实验 bigWig、[10 同板阴性对照](../../01_reference/docs/10_GSE299004_controls.md)清单和 bigWig，第 18 步 BED 和 `promoters.tsv`，第 45 步 `dap/`、`signal/` 和第 46 步 `evidence/` 同批结果 |
| 47C 置换和复检 | 仅需 47A 的 `matches.tsv` 和 47B 的 `by_gene.tsv`。复检还需对应的 47C 结果和相同置换次数 |

**先完成第 45 步峰和同板信号复检，以及第 46 步分级复检。** 准备好 `r`、`pyscenic` 与 [base](../../00_environment/03_base.md) 三个环境。47B 与第 45 步共用锁定的 pyBigWig 0.3.24。

### 47A · 匹配背景

[处理脚本](../scripts/47_match_background.R)只用表达、序列、候选编号和实验清单。不会根据哪条关系有峰来选择背景。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/47_match_background.R rice 07_validation/enrichment/rice/match
```

[独立复检](../scripts/check_background_match.py)从原始基因组正链复算碱基数和重复区间，用 Loom 重算检出率和均值，再从第 45 步的配对重建匹配顺序和各组成员。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 07_validation/scripts/check_background_match.py rice 07_validation/enrichment/rice/match
```

先检查 `match/coverage.tsv` 和 `match/balance.tsv`，判定匹配是否足够，再查看结合结果。每个处理脚本以 `DONE` 表示生成完毕。复检要确认退出码为 0 且日志包含相应的 `PASS`。

### 47B · 对候选和背景统一打分

[处理脚本](../scripts/47_score_background.py)读取原始峰顶，按全启动子逐碱基取均值。每个候选的峰顶样本数、同时满足信号条件的样本数及等级都要与第 45、46 步一致。

```bash
pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/47_score_background.py rice 07_validation/enrichment/rice/match 07_validation/enrichment/rice/score
```

[独立复检](../scripts/check_background_dap.py)从启动子反查原峰所在行，用 1 基闭区间重建归属，按 bigWig 信号分段的有效长度加权复算全部均值。

```bash
pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/check_background_dap.py rice 07_validation/enrichment/rice/match 07_validation/enrichment/rice/score
```

### 47C · 置换检验

[处理脚本](../scripts/47_permute.R)的四个参数依次是匹配目录、打分目录、每个 TF 的置换次数、新输出目录。正式结果使用 10,000 次。小规模试跑可单独改用 200 次，输出改到 `pilot`，复检也要同步改这两处。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/47_permute.R 07_validation/enrichment/rice/match 07_validation/enrichment/rice/score 10000 07_validation/enrichment/rice/permute
```

[独立复检](../scripts/check_enrichment.R)按匹配组的行号重建每次抽取的标签，按单个指标重新计数。另用尾概率递推和手算 BH 公式复查全部列。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/check_enrichment.R 07_validation/enrichment/rice/match 07_validation/enrichment/rice/score 10000 07_validation/enrichment/rice/permute
```

本批复检摘要如下。脚本会根据输入重算，不要求其他批次具有相同数量。

```text
PASS  47A  TF 8 candidates 1545 matches and balance OK
PASS  47B  scored 7684 candidates 1545 samples 16458 tracks 38
PASS  47C  TF 8 tests 32 permutations 10000
```

## 匹配规则

同一 MSU7 基因座的 [GSE299004 实验](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE299004)须覆盖至少两份 GSM、两块板。第 45 步同来源的 1,878 条候选中，`LOC_Os01g18240` 只有一份实验，333 条关系不具备跨板比较条件。保留其余 8 个 TF 的全部 1,545 条关系，包括没有峰、没有通过信号条件的候选。只拿已经筛过的 628 条做分母会高估命中率。

背景从第 27 步保留的 27,980 个基因选取。每个 TF 分开匹配，排除 TF 自身及它的全部候选靶基因。其他 TF 的候选可以进入本 TF 的背景。背景基因的真实调控状态未知。同板阴性对照用于估计测序信号背景，两种背景不可替代。

| 特征 | 计算方法 | 允许的最大绝对差 |
| --- | --- | ---: |
| `gc` | 启动子 G 和 C 的数量除以 A、C、G、T 总数 | 0.05 |
| `detected` | 表达非零的 metacell 数除以本批总数 | 0.10 |
| `log2_mean` | 对第 28 步包含零的行均值取 log₂，输入已经过 log1p(CP10K) 处理 | 1 |
| `repeat_frac` | 启动子与重复序列区间并集重叠的碱基数除以窗口长度 | 0.10 |
| `shared_frac` | 同时属于其他启动子的碱基数除以窗口长度，按全部第 18 步启动子计算 | 0.15 |
| `usable_bp` | 启动子中 A、C、G、T 的碱基数 | 125 bp |

1. Chr1–Chr12 共用一个匹配池，ChrSy 和 ChrUn 分别单列。候选与自己的背景启动子不能相交。六项差值均需在上限内。上限和最多 4 个背景是本项目预设的选择。
2. 各差值除以上表对应上限后，平方并求和得到 `distance2`，保留 10 位小数。先匹配可选背景少的候选，再按编号。每个组优先选距离最近的基因，距离相同时按 MSU7 编号排序。同一 TF 内不重复使用背景，跨 TF 可复用。
3. 组内至少 1 个、最多 4 个背景。缺乏条件相近的基因时记 `NO_MATCH`。合格基因已被先前匹配组用完时记 `USED_UP`。这两类保留原始判定，均不参与检验。
4. 各组权重相等。组内 k 个背景基因各占 1/k。标准化均值差（SMD）是两组均值之差除以匹配前两组方差平均数的平方根。匹配后沿用原分母。分母为零或方差无法估算时保留 `NA`。本批 48 项比较匹配后最大绝对 SMD 为 0.0863。平衡诊断用于检查已测量特征，不能保证其余条件都可比。[平衡诊断方法](https://pubmed.ncbi.nlm.nih.gov/19757444/)

## 四个指标和检验口径

各指标逐层包含，每条 TF–基因关系在同一指标内最多计一次。下表由严到宽。具体的联合判定见[第 46 步](46_dap_grades.md#分级依据)。

| 指标 | 命中条件 |
| --- | --- |
| `P1` | 跨板两个样本的峰顶都在两峰交集内，均唯一归属目标启动子，两个实验均值都严格高于各自同板最高对照 |
| `expanded` | P1 或 P2。位置要求相同，信号门槛放宽为各自同板中位数 |
| `supported` | 至少两个 GSM 各自同时满足启动子内有峰顶、均值高于同板中位数，对应第 46 步纳入范围 |
| `summit_multi` | 至少两个 GSM 在同一启动子内有峰顶，不设信号门槛 |

对于每个 TF 和每个指标，在每个已匹配组中记候选是否命中为 y，背景数为 k，背景命中数为 h。

- **背景期望** `background_expected` 为各组 h/k 的和。实际命中数 `observed` 除以它得到 `fold_background`。分母为零时倍数留 `NA`，不加伪计数。
- **置换期望** `null_expected` 为各组 (y+h)/(1+k) 的和。零假设是在已匹配组中，候选标签可交换。每次每组等概率抽一个成员作为候选，原候选也可被抽中。组间独立抽取，四个指标共用同一次标签分配。TF 按编号排序，种子为 47000 加从 1 开始的序号，R 使用 Mersenne-Twister 和 Rejection 抽样。换 TF 清单可能改变种子。
- **单侧检验** 比较置换命中总数是否大于或等于观测值。若 B 次中有 b 次满足，`p_empirical=(b+1)/(B+1)`。10,000 次置换的最小报告值约为 0.0001。另按组内命中概率逐组递推条件零分布，给出 `p_exact`。精确值仍依赖同一组内可交换假设。[随机置换方法](https://link.springer.com/article/10.1007/s11749-017-0571-1) · [经验 P 值计算](https://pubmed.ncbi.nlm.nih.gov/21044043/)
- **多重检验** 对全部有匹配组的 TF × 四个指标一起进行 [BH 校正](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/p.adjust.html)。本批共 32 项。主结果用 `q_BH < 0.05` 且 `observed > background_expected`。精确检验单独校正为 `q_exact_BH`，用于核对抽样误差。没有匹配组的 TF 不检验，若所有组都未匹配则停止。

## 本批结果

1,524 条候选各匹配到 4 个背景，12 条有 3 个、2 条有 2 个、3 条有 1 个，共 6,139 个 TF–背景基因配对。4 条未匹配，包括 P1 和 P2 各 1 条、其余 2 条未达到多样本峰顶条件。一条未匹配关系来自 ChrSy，未为增加覆盖而放宽阈值。

| 指标 | 全部 1,545 条中的命中 | 已匹配 1,541 条中的命中 | 仅背景期望 | 相对背景倍数 | 置换期望 | 通过校正的 TF |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| P1 | 364 | 363 | 96.83 | 3.75 | 150.38 | 7/8 |
| P1 或 P2 | 521 | 519 | 165.33 | 3.14 | 236.68 | 7/8 |
| 多样本峰顶及信号 | 628 | 626 | 205.58 | 3.04 | 290.58 | 7/8 |
| 多样本峰顶 | 740 | 738 | 276.33 | 2.67 | 369.77 | 7/8 |

P1 的逐 TF 结果如下。置换区间为命中数零分布的 2.5% 和 97.5% 经验分位数，检验使用单侧上尾。

| TF | 已匹配数 | 命中 | 仅背景期望 | 倍数 | 置换区间 | q_BH |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| LOC_Os01g69980 | 56 | 43 | 9.25 | 4.65 | 11–22 | 0.000188 |
| LOC_Os02g33430 | 203 | 39 | 27.00 | 1.44 | 21–38 | 0.02954 |
| LOC_Os03g61760 | 4 | 0 | 0 | NA | 0–0 | 1 |
| LOC_Os08g37970 | 117 | 30 | 6.25 | 4.80 | 6–17 | 0.000188 |
| LOC_Os08g44050 | 13 | 2 | 0 | NA | 0–2 | 0.04640 |
| LOC_Os10g28340 | 316 | 78 | 9.00 | 8.67 | 15–31 | 0.000188 |
| LOC_Os10g40810 | 816 | 159 | 41.33 | 3.85 | 51–78 | 0.000188 |
| LOC_Os10g41200 | 16 | 12 | 4.00 | 3.00 | 3–9 | 0.000533 |

本批经验检验和条件精确检验在 0.05 阈值下结论一致。请注意以下限制。

- `LOC_Os08g44050` 只有 13 个匹配组、2 条 P1，52 个背景中没有 P1 命中。置换检验仍可计算，单侧精确 P 为 0.04。该 TF 的结果接近阈值，应谨慎解读。另一个 TF `LOC_Os03g61760` 仅有 4 条候选，候选和背景均未命中，不能据此排除结合。
- 多个 TF 可共享基因及对照轨道，邻近窗口和四个指标也可能相关。汇总只作描述，不给全网络合并 P 值。TF 层面的 q 值不代表某条边成立的概率。
- 匹配是观察性比较，没有直接匹配测序可比对性、染色质开放程度或 TF 家族。全启动子信号和峰来自同批测序。结果支持相对于可比背景的体外结合富集，无法推出体内因果方向、特定细胞类型的调控或全网络准确率。

## 读表与抽查

文件均相对 `07_validation/enrichment/rice/`。先查 `match/coverage.tsv`，再读 `permute/summary.tsv` 和 `permute/by_tf.tsv`。

| 文件 | 一行对应的内容 |
| --- | --- |
| `match/features.tsv` | 一个表达过滤通过的基因，含坐标、各计数和六个匹配特征 |
| `match/matches.tsv` | 一个候选及其组内的一个成员。按 TF、target 定组，gene 是当前成员，rank 0 表示候选，1–4 为背景。compatible 是分配前的合格数，controls 是实际分配数 |
| `match/coverage.tsv`、`balance.tsv` | 前者按 TF 报告可用背景及匹配缺口，后者按 TF 和特征报告均值、SMD 与最大绝对差 |
| `score/summits.tsv` | 一个启动子内峰顶的 GSM、原始行号、0 基坐标和启动子归属数 |
| `score/by_sample.tsv`、`by_gene.tsv` | 每份实验在候选或背景启动子上的信号，以及每个 TF–基因的样本数和等级。NONE 表示未入第 46 步分级范围 |
| `permute/pairs.tsv` | 匹配组成员、原分级和四个命中标记。含未匹配候选 |
| `permute/permutation_counts.tsv` | 一个 TF 一次标签置换后的四个命中数。本批 80,000 行 |
| `permute/by_tf.tsv` | 一个 TF 的一项检验。含全体和匹配后计数、两种期望、置换均值及区间、达到观测值的次数、两种 P 值和对应校正值 |
| `permute/summary.tsv` | 一个指标在所有 TF 中的描述性合计。倍数由合计命中数除以合计背景期望得到 |

查看 P1 的逐 TF 统计。

```bash
awk -F '\t' 'NR==1 || $2=="P1"' 07_validation/enrichment/rice/permute/by_tf.tsv
```

查看没有合格背景的候选。用 TF 和 gene 两列可以在 `score/` 追溯信号和原始峰。

```bash
awk -F '\t' 'NR==1 || $8!="MATCHED"' 07_validation/enrichment/rice/match/matches.tsv
```

## 提交到 Slurm

每条命令可独立提交。下面是与前文相同的六项任务，已有直接运行结果就无需重复提交。按集群规定添加账户和分区，确认计算节点可以调用 Pixi。先核对 `sacct` 中的 `COMPLETED`、退出码 `0:0` 和本次日志，再决定是否继续。

**47A 匹配**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=6G --time=00:45:00 --output=07_validation/47_match_%j.out --wrap="pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/47_match_background.R rice 07_validation/enrichment/rice/match"
```

**47A 复检**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=6G --time=00:45:00 --output=07_validation/47_match_check_%j.out --wrap="pixi run --locked --no-install --offline -e pyscenic python -I -B 07_validation/scripts/check_background_match.py rice 07_validation/enrichment/rice/match"
```

**47B 打分**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=6G --time=00:45:00 --output=07_validation/47_score_%j.out --wrap="pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/47_score_background.py rice 07_validation/enrichment/rice/match 07_validation/enrichment/rice/score"
```

**47B 复检**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=6G --time=00:45:00 --output=07_validation/47_score_check_%j.out --wrap="pixi run --locked --no-install --offline -e base python -I -B 07_validation/scripts/check_background_dap.py rice 07_validation/enrichment/rice/match 07_validation/enrichment/rice/score"
```

**47C 置换**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=6G --time=00:45:00 --output=07_validation/47_permute_%j.out --wrap="pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/47_permute.R 07_validation/enrichment/rice/match 07_validation/enrichment/rice/score 10000 07_validation/enrichment/rice/permute"
```

**47C 复检**

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=6G --time=00:45:00 --output=07_validation/47_permute_check_%j.out --wrap="pixi run --locked --no-install --offline -e r Rscript --vanilla 07_validation/scripts/check_enrichment.R 07_validation/enrichment/rice/match 07_validation/enrichment/rice/score 10000 07_validation/enrichment/rice/permute"
```

第 47 步到此停止。所有脚本只执行本次调用的任务，不自动提交后续作业。
