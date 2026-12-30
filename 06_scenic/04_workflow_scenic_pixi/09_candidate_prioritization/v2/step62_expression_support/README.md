# 第 62 步 · TF 与靶基因在什么细胞类型中表达一致

[回到 09 V2 总览](../README.md)　·　[统一运行顺序](../docs/commands.md)

**V2 运行名**　示例使用 `rice`。若从第 61 步改用 `repeat66`，请同步替换 09 V2 的输入、输出和查询路径中的运行名。第 02 至 08 模块路径保持不变。

[统计口径与字段](docs/62_rules.md) · [分组计算](scripts/62a_expression.py) · [分组复检](scripts/check_expression.R) · [汇总](scripts/62b_review.py) · [汇总复检](scripts/check_review.R)

先看同一个器官的两份样本中，TF 与靶基因是否都呈正相关。再比较各自样本中这个细胞类型与其余类型的表达和共同检出率。保留第 61 步所有 19,424 条关系及其顺序，其中 187 条 96/96 关系另存一份。**本步不更改优先级。** 同一批表达数据已用于推断网络，这里检查表达是否吻合，不能据此证明体内调控。

## 已有结果时

在含 `pixi.toml` 的项目根目录操作。以下路径在 `09_candidate_prioritization/v2/step62_expression_support/` 下。源代码包不带数据。

| 文件 | 看什么 |
|---|---|
| `review/rice/summary.tsv` | 全集、重点、其余、01A 和 01B 的分母及至少有一组符合条件的关系数 |
| `review/rice/robust_edges.tsv` | 187 条关系各自可比多少组、哪些组有表达支持、多少组有方向分歧 |
| `review/rice/robust_contexts.tsv` | 一条关系在一个器官或一个器官内细胞类型的两份样本是否一致。`ALL` 表示整个器官 |
| `cell_type/rice/robust.tsv` | 每份样本的 metacell 数、检出、两种相关系数和同样本背景差，核对组别的原始依据 |
| `review/rice/all_edges.tsv`、`review/rice/contexts.tsv.gz` | 同样口径的全集，包括上述 187 条。其余关系不充当阴性对照 |

**先看分母。** `localized` 表示两份样本共同支持、且相对同一器官其余类型表达较高。`sensitivity` 再要求相关系数和共同检出率差达到更高门槛。它们都按具体分组判定。`NA` 表示不适用或无法评估。

```bash
cat 09_candidate_prioritization/v2/step62_expression_support/review/rice/summary.tsv
```

**只看满足加严条件的重点分组。** 第 17 列为 `sensitivity`。一条关系可能出现多次。

```bash
awk -F '\t' 'NR==1 || $17==1' 09_candidate_prioritization/v2/step62_expression_support/review/rice/robust_contexts.tsv
```

**回看一条关系的全部分组。** 示例用 `review_order=1` 定位首条关系，也可换成同批次的其他查阅序号。先核对 `paired`、`localized`、`sensitivity`，再回查某个具体细胞类型的两份样本。

```bash
awk -F '\t' 'NR==1 || ($1==1)' 09_candidate_prioritization/v2/step62_expression_support/review/rice/robust_contexts.tsv
```

```bash
awk -F '\t' 'NR==1 || ($1==1 && $5=="Root" && $6=="Exodermis")' 09_candidate_prioritization/v2/step62_expression_support/cell_type/rice/robust.tsv
```

查 187 条之外的关系，把上面两条命令的输入分别换成解压后的 `contexts.tsv.gz` 和 `all.tsv.gz`。例如查看全量表中某一组达到加严条件的条数。

```bash
gzip -dc 09_candidate_prioritization/v2/step62_expression_support/review/rice/contexts.tsv.gz | awk -F '\t' '$5=="Root" && $6=="Exodermis" && $17==1 {n++} END {print n+0}'
```

## 运行和复检

需使用含 09 V2 的维护版和同批次的第 61 步结果。确认[输入清单](docs/62_rules.md#输入清单)齐全，Pixi 的 `pyscenic`、`base`、`r` 环境已安装。以下命令不联网、不安装软件、不改锁文件。每个代码块只做一件事。

- **结果已在时只运行对应的独立复检。** 新算时先完成一项计算，看到 `DONE` 且退出码为 0，再运行该项复检。三个范围可以分别提交。处理或复检报错时停下查明原因。
- 重算可把下方 8 个命令结尾的 `rice` 统一改为新的运行名，例如 `repeat66`。请先完成同名的第 61 步。运行名以字母或数字开头，只含英文字母、数字、下划线、短横线。每个范围各自拒绝已有目录。中断后保留现场，从第 61 步换新名重算。汇总时三个范围必须使用同一运行名。
- 最后看到 `PASS 62B`，再查看 `review/运行名/summary.tsv`。**到此停止**。脚本不提交作业、不自动启动下一项。

### 62A · 全部 metacell

首次计算

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 09_candidate_prioritization/v2/step62_expression_support/scripts/62a_expression.py global rice
```

独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 09_candidate_prioritization/v2/step62_expression_support/scripts/check_expression.R global rice
```

### 62A · 8 个器官

首次计算

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 09_candidate_prioritization/v2/step62_expression_support/scripts/62a_expression.py organ rice
```

独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 09_candidate_prioritization/v2/step62_expression_support/scripts/check_expression.R organ rice
```

### 62A · 56 个器官与细胞类型组合

首次计算

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 09_candidate_prioritization/v2/step62_expression_support/scripts/62a_expression.py cell_type rice
```

独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 09_candidate_prioritization/v2/step62_expression_support/scripts/check_expression.R cell_type rice
```

### 62B · 汇总关系和分组

确认前面三项复检均显示 `PASS 62A` 后，单独运行汇总。

```bash
pixi run --locked --no-install --offline -e base python -I -B 09_candidate_prioritization/v2/step62_expression_support/scripts/62b_review.py rice
```

独立复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 09_candidate_prioritization/v2/step62_expression_support/scripts/check_review.R rice
```

## 在 Slurm 集群上逐项提交

本次每个作业用 1 核、时限 30 分钟。62A 计算申请 8G，62B 计算 6G，R 复检各 12G。按本机规定选择队列和账户。下面以**复检已有的全局结果**为例，先在项目根目录建日志目录，确认计算节点可以找到 `pixi`。

```bash
mkdir -p 09_candidate_prioritization/v2/step62_expression_support/logs
```

```bash
sbatch --ntasks=1 --cpus-per-task=1 --mem=12G --time=00:30:00 \
  --output=09_candidate_prioritization/v2/step62_expression_support/logs/check-global-%j.out \
  --wrap='umask 077 && pixi run --locked --no-install --offline -e r Rscript --vanilla 09_candidate_prioritization/v2/step62_expression_support/scripts/check_expression.R global rice'
```

把 `umask 077 &&` 后的命令换为所需单项命令，同时改日志前缀和内存。每个作业检查自己的日志及退出状态。提交成功只表示进入调度队列。
