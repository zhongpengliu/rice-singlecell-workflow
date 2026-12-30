# 第 63 步 · 候选 TF 与靶基因的匹配背景和参数敏感性

[回到 09 V2 总览](../README.md)　·　[统一运行顺序](../docs/commands.md)

**V2 运行名**　示例使用 `rice`。若从第 61 步改用 `repeat66`，请同步替换 09 V2 的输入、输出和查询路径中的运行名。第 02 至 08 模块路径保持不变。

[匹配规则、分母与置换](docs/63_rules.md)　·　第 62 步说明位于 `../step62_expression_support/README.md`

本步检验 187 条稳健关系的表达支持是否超过**同一 TF 下、靶基因表达量和检出率相近、可比较的细胞类型数相近**的候选，同时检查改变门槛后结果如何变化。保留第 61 步全部 19,424 条关系及原档位和查阅顺序。不会生成新优先级。

## 已有结果时

从含 `pixi.toml` 的项目根目录操作。以下表都在 `09_candidate_prioritization/v2/step63_robustness/` 内。`rice` 是本批正式运行名。表的第一行为列名，制表符分隔。`NA` 表示缺失或不适用。源码包不含结果数据。

| 先读什么 | 如何使用 |
|---|---|
| `comparison/rice/robust.tsv` | 187 条重点关系各一行。先看 `match_status` 与 `n_reference`，再核对 `settings_tested`、`settings_hit`、`strict_types` 和 `strong_opposite_types` |
| `sensitivity/rice/by_setting.tsv` | 每个设置按全集、重点、其余、01A 和 01B 分开统计。比较时要同时看可评估的关系数与分组数 |
| `matching/rice/by_tf.tsv`、`balance.tsv` | 同 TF 参考池、匹配成功数、权重与匹配前后差异。先看 `MAIN10` 的 `ALL`，再看每个 TF |
| `comparison/rice/contrasts.tsv` | 先看原加严条件 `M10_R30_D10` 的 `edge` 和 `TF` 两行，核对方向和分母 |
| `permutation/rice/tests.tsv` | 对照置换分布、原始双侧 P 值及 16 项 Holm 校正值。这些是总体比较，不能分配给某条关系 |
| `sensitivity/rice/all_edges.tsv`、`support.tsv.gz`、`matching/rice/matches.tsv.gz` | 按 `TF` 与 `target` 两列回查任何候选的参数变化及进入、未进入匹配的原因 |

## 结果查询示例

看 187 条关系在基础条件与 27 个设置下的分母和命中数。

```bash
awk -F '\t' 'NR==1 || $5=="robust"' 09_candidate_prioritization/v2/step63_robustness/sensitivity/rice/by_setting.tsv
```

看主匹配的总计与 7 个 TF 各自的匹配覆盖。`ALL` 的参考总数只包括这 7 个 TF 的非重点关系。

```bash
awk -F '\t' 'NR==1 || $1=="MAIN10"' 09_candidate_prioritization/v2/step63_robustness/matching/rice/by_tf.tsv
```

查同时满足 27 个设置的重点关系。依次保留编号、原档位、基因对、设置分母、命中数、比例、全中标记、匹配状态、同层参考数、对应类型和强反向类型。

```bash
awk -F '\t' 'NR==1 || $16==1' 09_candidate_prioritization/v2/step63_robustness/comparison/rice/robust.tsv | cut -f1-4,13-17,19,26-27
```

比较主设计在原加严条件下的两种权重。`diff_pp` 等于重点支持率减去分层加权后的参考支持率，单位为百分点。

```bash
awk -F '\t' 'NR==1 || ($1=="MAIN10" && $2=="M10_R30_D10")' 09_candidate_prioritization/v2/step63_robustness/comparison/rice/contrasts.tsv
```

逐个去掉一个 TF，查看按关系等权的加严支持率差是否改变方向。

```bash
awk -F '\t' 'NR==1 || ($2=="M10_R30_D10" && $4=="edge")' 09_candidate_prioritization/v2/step63_robustness/comparison/rice/leave_one_tf.tsv
```

查看 16 项置换对照。`null_lo_pp` 和 `null_hi_pp` 是零分布分位点。

```bash
cat 09_candidate_prioritization/v2/step63_robustness/permutation/rice/tests.tsv
```

查某一条关系的主匹配层，下例选用同批次的 `review_order=1`，可替换为其他查阅序号。

```bash
gzip -dc 09_candidate_prioritization/v2/step63_robustness/matching/rice/matches.tsv.gz | awk -F '\t' 'NR==1 || ($1=="MAIN10" && $2==1)'
```

## 分开运行与复检

将本模块放在 `09_candidate_prioritization/v2/step63_robustness/`，使用第 61、62 步的 V2 路径。先确认[输入清单](docs/63_rules.md#输入清单)齐全。Python 使用已安装的 Pixi `base` 环境和其中的 pandas、NumPy，R 使用 `r` 环境和 data.table。以下命令不会安装软件、联网或改写锁文件。

- **已有输出时只运行每一项的第二条命令做复检。** 首次运行按 A、B、C、D 顺序执行，每个代码块单独运行或单独提交。第一条看到 `DONE` 且退出码为 0 后，再运行第二条。看到相应的 `PASS` 且退出码为 0，才继续下一项。
- 前一项的输出是后一项的输入。脚本不会自动调起下一项。若目录已存在，会拒绝覆盖。若出错或中途退出，请保留现场，核对日志。重算时把下面八个命令末尾的 `rice` 统一改为一个新名字，例如 `repeat66`。
- 第 61、62 步须已生成同名批次。运行名仅用英文字母、数字、下划线和短横线，以字母或数字开头。每步处理和复检要用同一个名字。
- 看到 `PASS 63D` 后停止。请先读 `comparison/运行名/robust.tsv`、`contrasts.tsv` 和 `permutation/运行名/tests.tsv`，不要把没有匹配参考的关系列为验证失败。

### 63A　表达支持与参数敏感性

[处理](scripts/63a_sensitivity.py)　·　[独立复检](scripts/check_sensitivity.R)

```bash
pixi run --locked --no-install --offline -e base python -I -B 09_candidate_prioritization/v2/step63_robustness/scripts/63a_sensitivity.py rice
```

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 09_candidate_prioritization/v2/step63_robustness/scripts/check_sensitivity.R rice
```

### 63B　同一 TF 内分层匹配

[处理](scripts/63b_match.py)　·　[独立复检](scripts/check_match.R)

```bash
pixi run --locked --no-install --offline -e base python -I -B 09_candidate_prioritization/v2/step63_robustness/scripts/63b_match.py rice
```

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 09_candidate_prioritization/v2/step63_robustness/scripts/check_match.R rice
```

### 63C　匹配后比较与逐 TF 复查

[处理](scripts/63c_compare.py)　·　[独立复检](scripts/check_compare.R)

```bash
pixi run --locked --no-install --offline -e base python -I -B 09_candidate_prioritization/v2/step63_robustness/scripts/63c_compare.py rice
```

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 09_candidate_prioritization/v2/step63_robustness/scripts/check_compare.R rice
```

### 63D　匹配层内随机置换

[处理](scripts/63d_permute.py)　·　[独立复检](scripts/check_permutation.py)

```bash
pixi run --locked --no-install --offline -e base python -I -B 09_candidate_prioritization/v2/step63_robustness/scripts/63d_permute.py rice
```

```bash
pixi run --locked --no-install --offline -e base python -I -B 09_candidate_prioritization/v2/step63_robustness/scripts/check_permutation.py rice
```

## 提交到 Slurm

在项目根目录确认计算节点能找到 `pixi`，根据本地规定选账户和分区。正式运行每个作业单独申请 1 核，Python 6G、R 8G，时限 30 分钟。下面以复检已有的 63A 为例。

```bash
mkdir -p 09_candidate_prioritization/v2/step63_robustness/logs
```

```bash
sbatch --ntasks=1 --cpus-per-task=1 --mem=8G --time=00:30:00 \
  --output=09_candidate_prioritization/v2/step63_robustness/logs/check-63a-%j.out \
  --wrap='umask 077 && pixi run --locked --no-install --offline -e r Rscript --vanilla 09_candidate_prioritization/v2/step63_robustness/scripts/check_sensitivity.R rice'
```

运行其他项时，只替换 `umask 077 &&` 后的单项命令，并相应修改日志前缀和内存。提交成功仅表示进入队列，完成后还要查看该作业的退出状态和日志。
