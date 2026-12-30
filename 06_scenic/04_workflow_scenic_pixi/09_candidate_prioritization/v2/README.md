# 09 · 日本晴候选调控关系筛选与核查（V2）

[逐项运行](docs/commands.md)　·　[输入与软件](docs/inputs.md)　·　[新旧目录对照](docs/layout.md)　·　[独立验收](step66_review/README.md)

这个模块从已有单细胞网络、DAP-seq 验证及样本核查结果出发，生成可追溯的 TF 与靶基因候选表、证据分级、网络图以及中文报告。适用于已验收的日本晴 MSU7 v4.0.0 图谱。这里的 V2 只标记 09 模块的第二版目录与运行方式，不改变上游项目版本。

[工作流首页](../../README.md)　·　[版本与适用范围](../../05_tests/67_integration.md)

## 按目的选择入口

| 目的 | 从这里开始 |
|---|---|
| 我想直接看正式结果 | 在服务器打开 `step65_visualization/report/rice/candidates.html` 或 `candidates.pdf`。网页可在网络、组别和样本图之间联动高亮，另含 14 × 56 个组合的完整矩阵 |
| 我想查某个 TF 或靶基因 | 先查看 `step64_integration/graded/rice/robust.tsv` 的 187 条稳健关系，再用 `all_edges.tsv` 查全体候选。始终同时保留 `TF`、`target` 两列 |
| 我已有完整结果，只想验收 | 从项目根目录执行下方只读验收。若有原版 09 或另一份 V2，另用[结果比较命令](step66_review/README.md) |
| 我刚拿到源码 | 先读[上游输入与软件要求](docs/inputs.md)，再按[统一命令页](docs/commands.md)一次运行一项。源码包不含上游数据、Pixi 环境和正式结果 |

## 目录与运行顺序

下表的路径以 `09_candidate_prioritization/v2/` 为起点。每步保留自己的脚本、独立复检和读表说明。所有命令都从含 `pixi.toml` 与 `pixi.lock` 的**项目根目录**执行。

| 步骤 | 解决的问题 | 主要结果 |
|---|---|---|
| [61 候选排序](step61_ranking/README.md) | 结合证据如何分层，哪些 Regulon 的排名稳定 | `ranking/运行名/ranked_edges.tsv` |
| [62 表达支持](step62_expression_support/README.md) | 两份样本的表达方向与类型内检出结果是否一致 | `review/运行名/robust_edges.tsv` |
| [63 匹配及稳健性](step63_robustness/README.md) | 背景、参数与 TF 权重是否影响结论 | `comparison/运行名/robust.tsv`、`permutation/运行名/tests.tsv` |
| [64 证据分级](step64_integration/README.md) | 每条关系的依据、分母及余下疑点是什么 | `graded/运行名/review.tsv` 和 `evidence/运行名/robust_contexts.tsv` |
| [65 可视化与报告](step65_visualization/README.md) | 14 条查阅关系与 11 条优先关系分别在哪些组出现 | 8 张图、10 页 PDF 与离线 HTML |
| [66 整体验收](step66_review/README.md) | 27 份输入是否齐全，跨步骤成员和 69 个结果是否一致 | 只读检查，命令行显示 `PASS 66`。不启动其他任务 |

## 运行名是 09 内部的关联条件

`rice` 是正式运行名。新项目若已有同名输出，可以用 `repeat66` 或其他新名称从第 61 步完整复现。第 62 至 65 步处理与检查都读取 V2 内**相同运行名**的前序结果。第 02 至 08 模块仍读取原图谱的固定输入。新增运行名不会切换数据集，也不会借用旧 09 中的同名结果。

每项计算只写自己的新目录，已存在即停止。不要删除或覆盖已有结果。请先读日志、确认退出码为 0 和该项复检通过，再决定是否执行下一条命令。若只重新汇编报告，65E 仍允许单独指定报告名，见第 65 步说明。

## 常用的只读命令

核对输入和环境，完成后停止。

```bash
python3 -I -B 09_candidate_prioritization/v2/step66_review/scripts/check_inputs.py
```

核查已完成的 V2 `rice`。此命令只读结果，不能替代各步数值复检。

```bash
pixi run --locked --no-install --offline -e base python -E -s -B 09_candidate_prioritization/v2/step66_review/scripts/check_module.py rice
```

查看建议优先查阅的组合。输出保留 TF、靶基因、路径与核查标记等列，完整记录仍在原表中。

```bash
awk -F '\t' 'NR==1 || $7==1' 09_candidate_prioritization/v2/step64_integration/graded/rice/review.tsv
```

## 结论边界

19,424 条候选中，187 条在体外结合的 96 种设置下均命中。8 条满足全部 27 种表达设置，另有 6 条在加严达标的同一组合中得到两套 RSS 保留支持。两条路径在本批不重叠。有同层参考且未见强反向的 11 条只是优先查阅清单，其中 10 条来自同一 TF。总体匹配检验没有显示明确的整体表达富集。多组参数复用相同数据，不能算作独立实验。
