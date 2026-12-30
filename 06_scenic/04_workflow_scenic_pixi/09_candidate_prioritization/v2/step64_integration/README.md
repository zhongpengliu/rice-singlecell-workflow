# 第 64 步 · 多层证据整合与最终候选分级

[回到 09 V2 总览](../README.md)　·　[统一运行顺序](../docs/commands.md)

**V2 运行名**　示例使用 `rice`。若从第 61 步改用 `repeat66`，请同步替换 09 V2 的输入、输出和查询路径中的运行名。第 02 至 08 模块路径保持不变。

[分级与字段说明](docs/64_rules.md)　·　[证据整合](scripts/64a_integrate.py)　·　[整合复检](scripts/check_integration.R)　·　[候选分级](scripts/64b_grade.py)　·　[分级复检](scripts/check_grades.R)

以第 50、61 步保留的 187 条稳健关系为重点，整合体外结合、motif 来源、样本核查、表达与匹配信息。全部 19,424 条非自身候选仍按第 61 步的查阅顺序保存。这里的“最终”指本次证据整理的分档，不代表体内作用已获确认。

## 已有结果时

从含 `pixi.toml` 的项目根目录运行下方命令。表格均位于 `09_candidate_prioritization/v2/step64_integration/`，每张表第一行为列名，使用制表符分隔。`NA` 为不适用或缺失。源码包不包含内部结果。

| 先看哪张表 | 可以回答什么 |
|---|---|
| `graded/rice/summary.tsv` | 每档有多少关系、TF 和不同靶基因，哪些关系可评估 |
| `graded/rice/review.tsv` | 两条查阅路径涉及哪些关系，哪些仍需补看参考或方向分歧 |
| `graded/rice/robust.tsv` | 全部 187 条关系的原档位、最终等级、匹配状态和组别清单 |
| `graded/rice/all_edges.tsv` | 全部 19,424 条候选的档位和依据，包含没有匹配实验的记录 |
| `graded/rice/strict_contexts.tsv` | 加严达标的具体组别，两份样本的相关系数及同器官其他类型中的强反向 |
| `graded/rice/by_tf.tsv`、`by_group.tsv` | 逐 TF 核对集中度，逐组核对重点关系的可比分母 |
| `evidence/rice/all_edges.tsv` | 按 TF、靶基因追踪结合峰、位点、motif、RSS、表达及主匹配层 |
| `evidence/rice/robust_contexts.tsv` | 每条重点关系在 56 个原始组合中的依据，包含无法评估的行 |
| `evidence/rice/cohort_tests.tsv` | 第 63 步 16 项队列对照与置换结果，不能当作单条关系的 P 值 |

**先分清两列。** `final_grade` 表示结合与表达的证据档位，`first_review` 表示本轮建议优先查阅。前者不会因为参考暂缺而改变，后者还考虑同层参考、强反向及两条查阅路径。只筛 `first_review=1` 会遗漏需要回看的 G1 关系。

## 结果查询示例

查看档位与分母。重点和参考互斥，关系数应合计为 19,424。

```bash
cat 09_candidate_prioritization/v2/step64_integration/graded/rice/summary.tsv
```

查看两条路径中有表达匹配且未见强反向的关系。`review.tsv` 第 7 列为 `first_review`。

```bash
awk -F '\t' 'NR==1 || $7==1' 09_candidate_prioritization/v2/step64_integration/graded/rice/review.tsv
```

同一张表中回查暂未优先的记录，注意 `review_flag`。

```bash
awk -F '\t' 'NR==1 || $7==0' 09_candidate_prioritization/v2/step64_integration/graded/rice/review.tsv
```

查看全部 G1。输出保留原档位、最终等级、复核标记、表达匹配、模型边界、同层参考数和四个组别列表。

```bash
awk -F '\t' 'NR==1 || $5=="G1"' 09_candidate_prioritization/v2/step64_integration/graded/rice/robust.tsv | cut -f1-5,7,11,31,33,37-40
```

查看在加严命中组里，两套 RSS 都保持前 10 的记录。一个 TF 与靶基因组合可以出现多行。

```bash
awk -F '\t' 'NR==1 || $30==1' 09_candidate_prioritization/v2/step64_integration/graded/rice/strict_contexts.tsv | cut -f1-6,10-11,27-33
```

按 TF 查看重点关系、各档和优先查阅数量。其余 TF 仍保留在该表中。

```bash
awk -F '\t' 'NR==1 || $3>0' 09_candidate_prioritization/v2/step64_integration/graded/rice/by_tf.tsv
```

回查一条关系的结合与表达依据。示例按同批次 `review_order=1` 查询，跨批次时请改用 TF 和靶基因联合主键。

```bash
awk -F '\t' 'NR==1 || ($1==1)' 09_candidate_prioritization/v2/step64_integration/evidence/rice/all_edges.tsv
```

对重点关系，再同时指定器官和原始细胞类型，检查两份样本的相关系数和共同检出数。

```bash
awk -F '\t' 'NR==1 || ($1==1 && $5=="Root" && $6=="Exodermis")' 09_candidate_prioritization/v2/step64_integration/evidence/rice/robust_contexts.tsv
```

查看主匹配设计下不同权重的总体比较。不要把这四行按 TF 分配给关系表。

```bash
awk -F '\t' 'NR==1 || $1=="MAIN10"' 09_candidate_prioritization/v2/step64_integration/evidence/rice/cohort_tests.tsv
```

## 处理和独立复检

把本目录放在 `09_candidate_prioritization/v2/step64_integration/`，先确认[输入清单](docs/64_rules.md#输入清单)齐全。使用已安装的 Pixi `base` 环境和 `r` 环境，分别需要 pandas、NumPy 和 R 的 data.table。以下命令不安装包、不联网、不更新锁文件。

- **已有结果时只运行对应复检。** 首次处理按 64A 处理、64A 复检、64B 处理、64B 复检的顺序一次运行一个命令。检查退出码为 0 和相应的 `DONE` 或 `PASS`，再提交下一项。脚本不会自动执行后续命令。
- 两个处理脚本都会拒绝已经存在的结果目录。需要重算时请保留旧目录，把以下四条命令末尾的 `rice` 统一换成新的运行名，例如 `repeat66`。第 61 至 63 步须已通过同名批次的复检。使用英文字母、数字、下划线和短横线，并以字母或数字开头。
- 若运行中断，保留现场和日志。核实输入与原因，使用新名称重算。不要把未通过复检的结果用于下一个处理命令。

### 64A　按主键整合证据

生成 `evidence/运行名/`。先核对全量关系、重点组别、队列检验三种行数。

```bash
pixi run --locked --no-install --offline -e base python -I -B 09_candidate_prioritization/v2/step64_integration/scripts/64a_integrate.py rice
```

只读复检三张表，末行应显示 `PASS 64A`。

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 09_candidate_prioritization/v2/step64_integration/scripts/check_integration.R rice
```

### 64B　最终分级与查阅清单

确认 64A 复检通过后，单独生成 `graded/运行名/`。

```bash
pixi run --locked --no-install --offline -e base python -I -B 09_candidate_prioritization/v2/step64_integration/scripts/64b_grade.py rice
```

只读复检七张表，末行应显示 `PASS 64B`。**到这里停止。**

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 09_candidate_prioritization/v2/step64_integration/scripts/check_grades.R rice
```

## Slurm 提交示例

在项目根目录提交。确认计算节点能找到 `pixi`，按本地规则指定账户和分区。本批每个作业申请 1 个 CPU 核，Python 申请 6G、R 申请 8G，时限均为 30 分钟。下例只复检已有 64A。

```bash
mkdir -p 09_candidate_prioritization/v2/step64_integration/logs
```

```bash
sbatch --ntasks=1 --cpus-per-task=1 --mem=8G --time=00:30:00 \
  --output=09_candidate_prioritization/v2/step64_integration/logs/check-64a-%j.out \
  --wrap='umask 077 && pixi run --locked --no-install --offline -e r Rscript --vanilla 09_candidate_prioritization/v2/step64_integration/scripts/check_integration.R rice'
```

其他单项作业可替换 `umask 077 &&` 后的命令，相应修改内存和日志前缀。提交成功只表示进入队列，结束后还要核对退出码及日志。
