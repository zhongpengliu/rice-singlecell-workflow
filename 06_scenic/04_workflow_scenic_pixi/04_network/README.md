# 04_network · 从表达矩阵到调控子活性

[项目首页](../README.md) · [步骤依赖](../WORKFLOW.md#步骤依赖) · [Loom 导出](../03_expression/docs/29_loom.md) · [小型测试](../05_tests/README.md) · [下游分析](../06_downstream/README.md)

用 [pyscenic 环境](../00_environment/05_pyscenic.md) 在含 `pixi.toml` 和 `pixi.lock` 的项目目录运行。每个链接给出独立的处理、只读复检和 Slurm 命令。已有同名结果时仅复检。表中结果位置相对 `04_network/`。

| 步骤与命令 | 所需步骤 | 首先查看 |
| --- | --- | --- |
| [30 · 筛选网络推断用的 TF](docs/30_tfs.md) | 17、23、24、27、29 | `tfs/rice/grn_tfs.txt` |
| [31 · 用 GRNBoost2 推断候选网络](docs/31_grnboost2.md) | 29、30 | `grn/rice/adjacencies.tsv` |
| [32 · 用修正后的 ctx 筛选候选靶基因](docs/32_ctx.md) | 23、29、31 | `ctx/rice/ctx_main.tsv` |
| [33 · 计算 metacell 调控子活性](docs/33_aucell.md) | 29、32 主表 | `aucell/rice/auc.csv` |
| [34 · 整理 regulon 和成员证据](docs/34_regulons.md) | 32 主表、33 | `regulons/rice/regulons.tsv` |

## 先确认输入和版本

- **从本项目的表达数据开始**。第 30 步读取已验收的 TF 注释范围及表达基因筛选表，保留表达矩阵中的 PlantTFDB 或主表 TF。含 `LOC-Os` 的旧编号不能直接当作本版 `LOC_Os`。
- **自备候选网络**。有三列边表和配套表达矩阵时，先按[第 32 步的输入约定](docs/ctx.md#用自己的数据)逐项核对。后续 AUCell 使用基因 × metacell 的 Loom。
- **运行正式 ctx**。请使用 [run_ctx.py](scripts/run_ctx.py) 和 [check_ctx.py](scripts/check_ctx.py)。原版 0.12.1 存在[注释行序与靶基因错位风险](../02_database/docs/24_database_validation.md#原版与修正模式)。本项目仅修正当前进程及其 worker 使用的临时副本，不写入 Pixi 原包。
- **比较实验来源**。第 32 步可另跑 `experimental`。结果在 `ctx/rice_experimental/`，用于比较证据范围。还可以从主表[核对全部 55 个实验来源配对](docs/32_ctx.md#追溯实验来源配对)，区分没有合格模块和富集分数未达标。第 33、34 步默认用 `ctx/rice/ctx_main.tsv`，不要把两套结果拼在一起。

## 分清三类分数

| 字段 | 回答的问题 |
| --- | --- |
| 第 31 步 `importance` | 在当前预测模型中，这个 TF 的表达对目标基因表达贡献多大 |
| 第 32 步 `AUC`、`NES` | 一组候选基因在给定 motif 的启动子排名中是否靠前 |
| 第 33 步 `auc.csv` | 一个 metacell 中，调控子成员在高表达基因中富集到什么程度 |

候选边、motif 富集、调控子活性各有自己的单位。TF–motif 的证据等级只描述配对来源。预测成员仍需结合独立实验判断。

## 先用已有的对照测试

先准备[正式筛选库和第 24 步模拟输入](docs/ctx.md#准备输入)，再分别跑[主表](docs/ctx.md#主表测试)和[实验来源表](docs/ctx.md#实验来源表)。若没有正式库，先看[不依赖水稻原件的三个教学示例](../05_tests/README.md)。模拟输入与结果都放在 `05_tests/results/`。

## 文件位置

```text
04_network/
├── README.md
├── docs/           30–34 的操作说明和 ctx 修正细节
├── scripts/        每步处理和复检，另有共同的 ctx 成员解析
├── inputs/         可选，自备输入
├── tfs/            推断用 TF 名单和每个候选的去留
├── grn/            GRNBoost2 候选边
├── ctx/            主表与实验来源表分目录保存
├── aucell/         每个 metacell 的调控子活性
└── regulons/       成员证据表与 GMT、TXT 基因集
```

仅 README、`docs/` 和 `scripts/` 随源码提供。正式结果按运行名分目录，例如 `grn/rice/`。不要将已有结果目录作为新的输出目录。
