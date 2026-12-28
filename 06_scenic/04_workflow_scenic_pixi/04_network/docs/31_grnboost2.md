# 31 · 用 GRNBoost2 推断候选网络

[项目首页](../../README.md) · [模块目录](../README.md) · [处理脚本](../scripts/31_grnboost2.py) · [独立复检](../scripts/check_grn.py)

## 准备输入

输入同批次 `expression.loom` 和 `grn_tfs.txt`。使用 [Pixi 的 pyscenic 环境](../../00_environment/05_pyscenic.md)。大矩阵请申请单台计算节点，在该节点内运行本地 Dask 集群。

脚本使用官方 `grn` 入口，方法 `grnboost2`，种子 42。全部表达基因作为靶基因候选，TF 作为自变量。对 TF 本身建模时排除自身。**没有按前几千个基因、边数或重要性再做预筛选。**

`--workers 12 --threads 2 --memory 36GiB` 表示 12 个进程，每个进程 2 个计算线程，上限各 36 GiB。总计 24 个工作线程、432 GiB 的进程内存上限，另外给调度器、汇总和系统留空间。下方是本批次的资源申请示例，不是最低要求。内存有限时先减少 worker 数，仍需为单进程汇总完整边表留出内存。

## 处理

进入含 `pixi.toml` 的项目目录。以下命令在计算节点直接执行。已有 `04_network/grn/rice/` 时，请跳到复检或换新输出目录。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/31_grnboost2.py 03_expression/loom/rice/expression.loom 04_network/tfs/rice/grn_tfs.txt 04_network/grn/rice --workers 12 --threads 2 --memory 36GiB
```

## 独立复检

复检分块检查整表的编号、权重、降序、重复、自环与靶基因覆盖。再绕过 Dask，单独拟合按 Loom 顺序选定的首个 TF、中间基因和末基因，逐条比较这些靶基因的全部边与权重。其余靶基因只核查边表，没有重新拟合。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/check_grn.py 03_expression/loom/rice/expression.loom 04_network/tfs/rice/grn_tfs.txt 04_network/grn/rice
```

## 读取结果

首先在 `04_network/grn/rice/` 下查看 `adjacencies.tsv`。复检成功会显示 `PASS  31`。

| 文件或图名前缀 | 内容 |
| --- | --- |
| `adjacencies.tsv` | `TF`、`target`、`importance` 三列。原样保留所有正权重候选边，按重要性降序。权重反映模型贡献，不表示激活、抑制或概率。 |

本批次以 27,980 个基因、3,522 个 metacell 和 1,497 个 TF 运行，耗时 7 小时 19 分 56 秒，边表约 808 MB。独立复检约 2 分钟，确认 16,194,147 条正权重边，所有靶基因和 TF 均出现，3 个靶基因重新拟合结果一致。用时和数量供安排资源时参考，换数据或节点后会变化。

遇到 `Sending large graph` 警告时检查作业是否仍有计算和内存活动。若报告 `KilledWorker`、内存不足或缺失靶基因，应检查作业日志、原始表达是否恒定及节点资源。当前复检要求每个靶基因至少有一条正权重边。不要对不完整的输出执行 ctx。

[用 90 个模拟基因测试](../../05_tests/README.md#验证-grnboost2)。

## 提交到 Slurm

使用 Slurm 时，以这些命令替代直接执行。按集群要求补充分区和账户，确保计算节点的 `PATH` 中有 `pixi`。资源数是本批次的申请示例。每次提交一项，查日志和作业退出状态后再提交复检。

1. 处理。以下两种配置使用相同的输入和输出目录，只提交其中一种。原批次用 32 核。

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=32 --mem=490G --time=12:00:00 --output=04_network/31_build_%j.out --wrap='pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/31_grnboost2.py 03_expression/loom/rice/expression.loom 04_network/tfs/rice/grn_tfs.txt 04_network/grn/rice --workers 12 --threads 2 --memory 36GiB'
```

第 53 步的 64 核配置需要单台节点同时满足 64 核和 490G 的申请。16 个工作进程各用 4 个线程，共 64 个计算线程。每个进程的内存上限为 28 GiB，合计 448 GiB，另留 42 GiB 给主进程、调度和其他开销。仅调整并发与进程资源，算法、随机种子和候选基因保持不变。计算速度受内存带宽和调度影响，增加核数不保证用时减半。

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=64 --mem=490G --time=12:00:00 --output=04_network/31_build_%j.out --wrap='pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/31_grnboost2.py 03_expression/loom/rice/expression.loom 04_network/tfs/rice/grn_tfs.txt 04_network/grn/rice --workers 16 --threads 4 --memory 28GiB'
```

2. 复检。上述任一配置正常完成后，单独提交下方命令。

```bash
sbatch --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=24G --time=01:00:00 --output=04_network/31_check_%j.out --wrap='pixi run --locked --no-install --offline -e pyscenic python -I -B 04_network/scripts/check_grn.py 03_expression/loom/rice/expression.loom 04_network/tfs/rice/grn_tfs.txt 04_network/grn/rice'
```
