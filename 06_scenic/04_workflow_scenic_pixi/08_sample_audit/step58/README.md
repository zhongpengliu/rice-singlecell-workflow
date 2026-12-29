# 58 · 生物学重复一致性与 Regulon 活性方差复核

[样本核查](../README.md) · [第 38 步原模型](../../06_downstream/docs/38_variance.md) · [逐项运行与复检](docs/58_commands.md) · [第 59 步](../step59/README.md)

先读 `08_sample_audit/step58/review/rice/variance.tsv`。原第 38 步使用跨器官重复出现的两个编号，不能把该项直接解释为 16 份样本之间的变异。这里同时保留原设计和采用唯一样本 ID 的设计，原 `06_downstream/variance/rice/` 不改动。

## 需要的输入

| 来源 | 所需文件 |
|---|---|
| 第 26 步 | `03_expression/metacells/rice/metacells.tsv`、`group_summary.tsv` |
| 第 33 步 | `04_network/aucell/rice/auc.csv` |
| 第 38 步 | `06_downstream/scripts/io.R`、`06_downstream/variance/rice/variance.tsv` |
| 第 57 步 | `08_sample_audit/sources/rice/samples.tsv`、`08_sample_audit/coverage/rice/flow.tsv` 和 `replicates.tsv` |
| 本项目环境 | `pixi.toml`、`pixi.lock` 及已安装的 `r`、`base`、`database`。使用 `--locked --no-install --offline`，不修改环境 |

[read_rice.R](scripts/read_rice.R) 将 AUC 的 `Cell` 对齐到 `metacell_id`，按样本和分组复核第 57 步计数。使用第 38 步已有的读表和安全写入函数，保证 AUC 读法一致，所有表写好后才发布目录，重复运行不能覆盖已存在的输出。需要 Linux 环境中的 GNU `mv`。复检程序另读原表。

脚本包含本批次的规模、标签、拟合数量和边界情况检查。新数据集须重新审查这些前提。脚本只接受由字母、数字、下划线或短横线组成的运行名。输入始终来自原始 `rice`，运行名只选择第 58 步自己的输出。不要用 Python `-O` 模式，会关闭复检中的断言。

## 模型和复检顺序

以 `samples` 的 `bobyqa` 拟合作主结果。模型为 `AUC ~ (1 | organ) + (1 | cell_group) + (1 | sample)`。`labels` 保留旧标签，`nested` 换成器官内细胞类型，`no_flag` 排除两份旗叶样本。分别查看优化器与分组改变后的诊断。每个器官仅两份样本，不能将 metacell 当作新增的独立生物学重复。

1. **58A 核对两份重复**　[处理](scripts/58a_pairs.R)按器官内的细胞类型取均值。[Python 复检](scripts/check_pairs.py)从原始分组、样本来源和 AUC 单独重建所有配对。
2. **58B 拟合四种设计**　[处理](scripts/58b_fit.R)每次仅运行 `labels`、`samples`、`nested`、`no_flag` 中的一种，各自可以单独提交。对每种设计分别做 [R 复拟](scripts/check_fit.R)和 [Python 独立数值复检](scripts/check_reml.py)。R 任务各用 4 核。
3. **58C 核对零边界**　只依赖已验证的 `samples`。[处理](scripts/58c_boundary.R)在固定边界分量后重估其余项，[复检](scripts/check_boundary.R)换用 Nelder–Mead 并检验差值。
4. **58D 汇总对照**　同一运行名下的 A、四种 B 和 C 均完成并复检后，再单独运行[汇总](scripts/58d_review.R)和[复检](scripts/check_review.py)。本批次主表包含全部 140 行。

如只需核对汇总表与各分表是否相符，选择 58D 复检。完整数值核对还应运行四种设计各自的 R 和 Python 复检。使用[逐条命令](docs/58_commands.md)，同一步内保持运行名一致。

## 输出与读法

下列路径相对 `08_sample_audit/step58/`。方差列用 0–1 比例，乘以 100 才是百分比。表中行数为本批参考值。

| 目录 | 文件 | 读法 |
|---|---|---|
| `review/rice/` | `variance.tsv` · 140 行 | `status` 是本次主模型，`old_status` 是原模型。`organ`、`cell_type`、`sample`、`residual` 为主模型四个分量。`labels_refit` 和 `samples_default` 帮助区分优化设置和分组的影响 |
| 同上 | `counts.tsv` · 6 行 | 按设计和优化器汇总。主结果选 `samples` 的 `bobyqa` 行 |
| 同上 | `warnings.tsv` · 10 行 | `refit_status` 为同一设计更换优化设置后的状态，`final_status` 为主模型状态。`default_minus_refit_reml` 只在同一设计内比较 |
| 同上 | `sensitivity.tsv` · 140 行 | `sample_zero` 等标记只看样本项。`nested_change`、`no_flag_change` 是备选设计的样本占比减主模型占比 |
| `pairs/rice/` | `pairs.tsv` · 56 行 | 一行一个器官与原始细胞类型组合，含两份样本的细胞数、metacell 数、跨 Regulon 的相关及平均绝对差 `mae`、均方根差 `rmse` |
| 同上 | `organs.tsv` · 16 行 | 8 个器官分别按 metacell 等权、细胞类型等权比较，检查细胞组成影响 |
| 同上 | `regulons.tsv` · 140 行 | 每个 Regulon 跨 56 对比较。`positive_mc` 是非零 metacell 数，`positive_pairs` 是两边都有信号的组合数 |
| 同上 | `paired_auc.tsv` · 7,840 行 | 每个 Regulon 在每个组合的两份 AUC 均值。差值为 Rep2 减 Rep1 |
| `fits/设计名/rice/` | `fits.tsv` · 4 份共 840 行 | 保留每次拟合、边界分量、优化器返回码、梯度和原始诊断。`unit` 代表 `unit_term` 指定的分量 |
| `boundary/rice/` | `boundary.tsv` · 71 行 | `fixed_zero` 列出临时固定为零的项。仅用于边界复核，不替换主结果 |

**判读规则**　`REGULAR` 表示本模型通过数值检查且没有方差项落在阈值内。`BOUNDARY` 表示存在接近零的分量，应与 `boundary` 列一起报告。`WARNING` 需要继续核对诊断。`CONSTANT` 不拟合，比例记为 `NA`。`code_ok` 只反映返回码，边界行不能据此认定已完成所有梯度检验。
