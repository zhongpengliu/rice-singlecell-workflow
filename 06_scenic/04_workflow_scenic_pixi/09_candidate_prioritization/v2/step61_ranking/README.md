# 第 61 步候选调控关系排序

[回到 09 V2 总览](../README.md)　·　[统一运行顺序](../docs/commands.md)

**V2 运行名**　示例使用 `rice`。若从第 61 步改用 `repeat66`，请同步替换 09 V2 的输入、输出和查询路径中的运行名。第 02 至 08 模块路径保持不变。

[排序规则与输入](docs/61_rules.md) · [处理脚本](scripts/61_prioritize.py) · [独立复检](scripts/check_prioritization.R)

第 61 步回答两个问题。一条 TF–靶基因关系获得了哪些体外结合支持？对应的 Regulon 在哪些器官或细胞类型中稳定排在 RSS 前 10？先按结合证据分层，再在同层内参考分组稳健性。**相同 `priority` 的关系并列。** `review_order` 仅用来确定查阅顺序。

## 已有结果时从这里看

从含 `pixi.toml` 的项目根目录执行。正式批次在 `09_candidate_prioritization/v2/step61_ranking/ranking/rice/`。各表用制表符分隔，第一行为列名，`NA` 表示缺失或不适用。

| 文件 | 一行表示什么 | 建议用法 |
|---|---|---|
| `summary.tsv` | 优先级、结合类别和排名表现的一种组合 | 先核对各档关系数与分母。同一个 TF 或靶基因可能在不同档位重复出现 |
| `robust.tsv` | 96 种设置均命中的一条 P1 关系 | 共 187 条，`01A` 和 `01B` 均保留。先按 TF 各看一条，再展开该 TF 的其他关系 |
| `by_tf.tsv` | 一个 TF 及其 Regulon | 140 行，列出各 TF 的首个靶基因、检验标记和三类分组清单。先看 `assayed` 与 `robust` |
| `contexts.tsv` | 原始 RSS 前 10 的一个分组条目 | 390 行，按 `regulon` 查原始排名、各对照排名、样本与细胞覆盖 |
| `ranked_edges.tsv` | 一个 `TF` 和 `target` 联合主键 | 19,424 行的全集。保留实验未覆盖、实测未见相交和不完全可评估的候选 |

**先看 7 个稳健 TF 各自的首选。** 以下命令显示档位、TF 内名次、TF、靶基因、保持前 10 的分组数、可比分组数、不可比分组数和主模型状态。

```bash
cut -f2-5,9-12 09_candidate_prioritization/v2/step61_ranking/ranking/rice/robust.tsv | awk -F '\t' 'NR==1 || $2==1'
```

**再看这些 TF 的分组名称。** 依次为 TF、首个靶基因、稳健关系数、始终保留组、曾跌出组、不可比组。

```bash
awk -F '\t' 'NR==1 || $11>0' 09_candidate_prioritization/v2/step61_ranking/ranking/rice/by_tf.tsv | cut -f1,3,11,28-30
```

**回查某个 TF 在各组的名次。** 示例从稳健表首条记录读取 TF。原榜从未入选的 TF 在这张表中只有表头，请回到 `by_tf.tsv` 看 `pattern`。

```bash
awk -F '\t' 'NR==FNR {if (FNR==2) tf=$4; next} FNR==1 || $1==tf' 09_candidate_prioritization/v2/step61_ranking/ranking/rice/robust.tsv 09_candidate_prioritization/v2/step61_ranking/ranking/rice/contexts.tsv
```

**追溯单条关系的原始证据。** 用稳健表首条记录的两个基因编号同时匹配第 50 步总表。查看对应的两个 GSM、峰行号、motif 坐标和匹配情况。

```bash
awk -F '\t' 'NR==FNR {if (FNR==2) {tf=$4; gene=$5} next} FNR==1 || ($1==tf && $2==gene)' 09_candidate_prioritization/v2/step61_ranking/ranking/rice/robust.tsv 07_validation/integration/rice/all_edges.tsv
```

## 运行和复检

本模块使用已经验收的日本晴图谱 `rice`、已安装的 Pixi `base` 与 `r` 环境。R 复检使用 `data.table`。输入文件与本批次检查条件见[输入清单](docs/61_rules.md#输入清单)。仅拿到代码时须先准备这些文件。不要把第 52 步模拟结果当作这里的输入。

**已有 `ranking/rice/` 时直接运行复检。** 首次生成才运行处理命令。重算请将下方两个命令末尾的 `rice` 一起换成新的运行名，例如 `repeat66`。后续第 62 至 65 步使用同一运行名。第 02 至 08 模块的上游批次仍为 `rice`。运行名须以英文字母或数字开头，后续可含下划线和短横线。

### 处理

在允许计算的节点执行。建议先用 `umask 077` 限制新文件的访问权限。

```bash
pixi run --locked --no-install --offline -e base python -I -B 09_candidate_prioritization/v2/step61_ranking/scripts/61_prioritize.py rice
```

检查退出码为零和 `DONE  61`。输出目录已经存在或指向链接时脚本停止。若写入中断，保留现场，需要新运行名时从第 61 步重做。处理不会自动提交复检。

### 只读复检

```bash
pixi run --locked --no-install --offline -e r Rscript --vanilla 09_candidate_prioritization/v2/step61_ranking/scripts/check_prioritization.R rice
```

确认退出码为零，五张表均出现 `OK`。在本批次，最后一行应为下列内容。

```text
PASS 61 edges 19424 TFs 140 robust 187 01A 120 01B 67 contexts 390
```

复检会比较实际行序。用电子表格查看时请保持原始 TSV 不变。出错先检查批次、列名、主键和原始行序，避免通过更改验收数量绕过问题。

## 在 Slurm 上分别提交

如使用 Slurm，以下命令可替代上面的直接运行方式。先在工作流根目录确认 `pixi` 已加入 PATH，按本机要求补充分区、账号及 QoS。单项参考申请量为 1 核、4G、15 分钟。每条命令只提交一项任务，作业号只说明调度器已受理。

```bash
mkdir -p 09_candidate_prioritization/v2/step61_ranking/logs
```

提交处理。已经有结果时跳过。

```bash
sbatch --ntasks=1 --cpus-per-task=1 --mem=4G --time=00:15:00 --output=09_candidate_prioritization/v2/step61_ranking/logs/prioritize-%j.out --wrap='umask 077 && pixi run --locked --no-install --offline -e base python -I -B 09_candidate_prioritization/v2/step61_ranking/scripts/61_prioritize.py rice'
```

确认处理日志及退出状态正常后，单独提交复检。

```bash
sbatch --ntasks=1 --cpus-per-task=1 --mem=4G --time=00:15:00 --output=09_candidate_prioritization/v2/step61_ranking/logs/verify-%j.out --wrap='umask 077 && pixi run --locked --no-install --offline -e r Rscript --vanilla 09_candidate_prioritization/v2/step61_ranking/scripts/check_prioritization.R rice'
```

复检作业应为 `COMPLETED`、退出码 `0:0`，且日志末行有 `PASS 61`。检查到此结束。
