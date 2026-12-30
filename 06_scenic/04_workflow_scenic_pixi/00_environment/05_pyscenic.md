# 05 · 安装和测试 pySCENIC

本步将 pySCENIC 0.12.1 安装在项目内的 `.pixi/envs/pyscenic/`。用同一组模拟数据分别验证 GRNBoost2、cisTarget 筛选和 AUCell 评分。每条命令只做一项，看到 `PASS` 再手动运行下一项。

**使用正式排名库前**，请查看[第 24 步的靶基因复检](../02_database/docs/24_database_validation.md#原版与修正模式)。本步小型模拟测试通过后，仍需检查原版 pySCENIC 0.12.1 的靶基因行顺序。

## 准备

- 从仓库根目录执行。请先完成 [01 安装 Pixi](README.md) 和 [02 核对项目](02_init_pixi.md)，使用同一版本的 [pixi.toml](../pixi.toml) 和 [pixi.lock](../pixi.lock)。
- 已验证的平台为 Linux x86_64，glibc 2.28，Pixi 0.82.0。需要项目写权限、可用的 conda-forge 和 bioconda 软件源，或已缓存全部锁定的软件包。
- [base](03_base.md)、[database](04_database.md) 和 `pyscenic` 各自使用独立的 Python。此处不用激活 Conda，不依赖容器、真实水稻数据或第四步的结果目录。
- 本版锁定 202 个包，压缩文件合计约 298 MB。试装环境约 1.4 GiB，实际新增占用取决于缓存和文件系统。测试每项只用 1 个 worker，首次导入和编译可能需要一些时间。

## 安装

```bash
bash 00_environment/05_install_pyscenic.sh
```

[安装脚本](05_install_pyscenic.sh) 列出 19 个直接依赖，执行 `pixi install --locked -e pyscenic`。看到“pySCENIC 环境安装完成”后停止。若环境已存在，请直接测试。

| 用途 | 本版锁定版本 |
| --- | --- |
| 主程序 | Python 3.10.22、pySCENIC 0.12.1、Arboreto 0.1.6、ctxcore 0.2.0 |
| 计算 | NumPy 1.23.5、pandas 1.5.3、SciPy 1.9.3、scikit-learn 1.1.3、Numba 0.56.4 |
| 文件读写 | Loompy 3.0.8、h5py 3.16.0、PyArrow 10.0.1 |
| 并行与兼容性 | Dask 2023.4.1、Distributed 2023.4.1、multiprocessing_on_dill 3.5.0a4、setuptools 80.8.0 |
| 其他上游模块 | umap-learn 0.5.3、matplotlib-base 3.7.3、seaborn-base 0.12.2 |

## 测试 GRN

本次维护只调整这里的小型 GRN 测试。子进程用 `spawn` 启动，避免部分 Linux 节点在计算完毕后仍等待退出。继续调用环境内的原版 `arboreto_with_multiprocessing.py`，保留单 worker、GRNBoost2 和种子 1。程序仍需成功退出并通过权重复检。正式第 31 步使用自己的 Dask 集群与种子 42，不受这一改动影响。


```bash
bash 00_environment/05_test_pyscenic.sh grn
```

[测试脚本](05_test_pyscenic.sh) 先检查环境与依赖来源。[模拟数据脚本](../05_tests/pyscenic/make_example.py) 以种子 42 生成 60 个细胞、90 个基因和 20 个 motif，其中 18 个为背景对照。它直接构造用于验收的排名表。第四步的小库只有 4 个基因，无法按这里的 20 个基因下限测试筛选。

主测试用 [2 个模拟转录因子](../05_tests/pyscenic/tfs.txt) 和 `arboreto_with_multiprocessing.py`，指定 `--method grnboost2 --num_workers 1 --seed 1`。检查结果应为 178 条候选关系，每个转录因子各有 89 条，均排除自身。这是该模拟输入的预期值。

## 测试 ctx

以下是原版软件的小型安装测试。使用水稻正式库和自己的候选网络时，请转到 [04_network 的正式调用和复检](../04_network/docs/ctx.md)。直接执行 `pyscenic ctx` 不会带上本项目的[注释行序修正](../04_network/docs/ctx.md#修正方法)。

```bash
bash 00_environment/05_test_pyscenic.sh ctx
```

`pyscenic ctx` 读取上一步的关系表、Loom、Feather 排名库和 [motif 注释](../05_tests/pyscenic/motifs.tbl)。使用 `--mode dask_multiprocessing`，执行实际筛选。模拟库仅有 90 个基因，因此 `--rank_threshold` 取 50。其余关键参数为 `--auc_threshold 0.05`、`--nes_threshold 3.0`、`--min_genes 20`。请勿把模拟库的排名范围直接套到真实数据。

本版实测得到 9 条模块记录。不同分组规则可以产生相同的 TF 与 motif 配对。去重后应有 `TF_A / motif_A` 和 `TF_B / motif_B` 两组，各含 30 个基因，包括对应的 TF。

## 测试 AUCell

```bash
bash 00_environment/05_test_pyscenic.sh aucell
```

`pyscenic aucell` 读取原始模拟 Loom 和完整 ctx 结果，指定 `--auc_threshold 0.05 --seed 1`。成功时应显示 `60 个细胞 × 2 个调控子`。[检查脚本](../05_tests/pyscenic/check_result.py) 按名称核对全部 120 个 AUC。以下数值只适用于这组模拟数据。

| 模拟细胞 | TF_A(+) | TF_B(+) |
| --- | --- | --- |
| cell00 至 cell19 | 0.05 | 0 |
| cell20 至 cell39 | 0 | 0.05 |
| cell40 至 cell59 | 0 | 0 |

## 可选的 Dask 对照

```bash
bash 00_environment/05_test_pyscenic.sh dask
```

已有 `grn` 结果后即可单独运行。该项使用 `pyscenic grn` 和本机 Dask 进程，按 TF 和基因名对齐后比较全部 178 条权重。需要允许本地进程间通信。`ctx` 和 `aucell` 只使用主测试的结果。

## 结果位置

默认目录为 `05_tests/results/pyscenic/run_01/`。每次只新增选中的测试子目录。

| 相对路径 | 内容 |
| --- | --- |
| `grn/cells.loom` | 模拟表达矩阵，含基因名和细胞名 |
| `grn/toy.genes_vs_motifs.rankings.feather` | 模拟 Feather v2 排名库 |
| `grn/grn.tsv` | TF、候选靶基因和重要性权重 |
| `ctx/ctx.tsv` | 富集结果、计算背景与调控子成员 |
| `aucell/auc.csv` | 细胞 × 调控子活性矩阵 |
| `dask/grn.tsv` | 可选的独立 GRN 对照 |

## 复测

已有的测试目录不会被覆盖。复测时将同一个新运行名加在每条命令末尾，仍然一次只执行一项。运行名以英文字母或数字开头，可含短横线和下划线。

```bash
bash 00_environment/05_test_pyscenic.sh grn run_02
```

```bash
bash 00_environment/05_test_pyscenic.sh ctx run_02
```

```bash
bash 00_environment/05_test_pyscenic.sh aucell run_02
```

可选对照也使用同一运行名。

```bash
bash 00_environment/05_test_pyscenic.sh dask run_02
```

## 日常使用与维护

在当前终端按[第一步](README.md#验证与日常使用)设置好 `pixi` 路径后，可以单独查版本或帮助。pySCENIC 0.12.1 的命令行不接受 `--version`。

```bash
pixi run --locked --no-install --offline -e pyscenic python -I -c "from importlib.metadata import version; print(version('pyscenic'))"
```

```bash
pixi run --locked --no-install --offline -e pyscenic pyscenic -h
```

| 现象 | 处理方法 |
| --- | --- |
| 提示缺少前一步结果 | 核对运行名和上一步的 `PASS`，按 `grn`、`ctx`、`aucell` 的顺序执行 |
| 当前测试中断或目录已存在 | 保留原目录排查，复测请换运行名。中断留下的文件不能当作通过证明 |
| 出现 `lock file not up-to-date` | 从同一版本取回清单与锁文件。安装中断若残留不完整环境，可在干净的仓库副本重新安装 |
| ctx 打印 `mask_dropouts=False` 或 pandas `FutureWarning` | 本版测试中观察到这两类上游提示。保留原参数，继续核对是否正常退出以及是否显示 `PASS` |
| 本机不允许启动 Dask 调度器 | 在允许本地进程通信的节点单独运行可选对照。不要改写主测试结果 |

维护时在独立副本中调整 `[feature.pyscenic.dependencies]` 并重新锁定。保持 Dask 与 Distributed 版本匹配，注意 UMAP 与 scikit-learn 的兼容性。参考 [pySCENIC 官方说明](https://pyscenic.readthedocs.io/en/latest/)、[0.12.1 依赖清单](https://github.com/aertslab/pySCENIC/blob/0.12.1/requirements.txt) 和 [GRNBoost2 多进程入口](https://github.com/aertslab/pySCENIC/blob/0.12.1/src/pyscenic/cli/arboreto_with_multiprocessing.py)。

完成后到此停止。测试只覆盖小规模模拟输入，不能据此推断真实水稻网络质量、大规模任务耗时或多节点性能。
