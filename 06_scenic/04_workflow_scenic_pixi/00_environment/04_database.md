# 04 · 安装和测试 database

`database` 提供 cisTarget 建库所需的 Python 环境。建库源码和 Cluster-Buster（`cbust`）另放在项目的 `tools/database/`。安装环境、安装工具、测试各执行一次，互相独立。下列命令均从仓库根目录运行。

## 准备

- 已完成 [01 安装 Pixi](README.md) 和 [02 核对项目](02_init_pixi.md)。建议先通过 [03 基础测试](03_base.md#测试)。两个环境独立，不用激活 `base`。
- 使用本版本的 [pixi.toml](../pixi.toml) 和 [pixi.lock](../pixi.lock)。需要可写的 Linux x86_64 项目目录。本次验证使用 glibc 2.28 和 Pixi 0.82.0。
- 首次安装需要能访问 conda-forge 和 bioconda，或已有完整的软件包缓存。138 个包的压缩文件合计约 185 MB，试装环境约 774 MiB。实际新增占用取决于缓存和文件系统。
- 安装外部工具需要 GNU tar 和常用 GNU 命令。在线方式还需要系统能执行 `curl`，并能访问 GitHub 和 Aertslab。无法访问时可用[本地文件安装](#用本地文件安装工具)。

## 安装环境

```bash
bash 00_environment/04_install_database.sh
```

[安装脚本](04_install_database.sh) 按锁文件列出 12 个直接依赖，执行 `pixi install --locked -e database`。看到“database 环境安装完成”后检查项目内的 `.pixi/envs/database/`。若已安装，直接检查下一项。

| 用途 | 本版锁定版本 |
| --- | --- |
| 运行环境 | Python 3.10.22、setuptools 80.8.0 |
| 矩阵和统计 | NumPy 1.21.6、pandas 2.0.3、SciPy 1.11.2、Numba 0.57.1 |
| 文件和序列 | PyArrow 23.0.0、python-flatbuffers 25.12.19、Biopython 1.88、pyfaidx 0.9.4、PyYAML 6.0.3 |
| 读回排序库 | ctxcore 0.2.0 |

## 安装建库工具

```bash
bash 00_environment/04_install_database_tools.sh
```

[工具安装脚本](04_install_database_tools.sh) 下载 [Aertslab 建库源码](https://github.com/aertslab/create_cisTarget_databases/tree/304d5dc1b15e5c923908a50a1ec291c3faaccf9c) 和 [官方 cbust 程序](https://resources.aertslab.org/cistarget/programs/cbust)，核对源码目录、入口脚本和程序报告的提交号，再将工具放到 `tools/database/`。完成后应看到 `commit: 5911cd6`。测试通过相对路径调用工具，无需改 `PATH`。

### 用本地文件安装工具

在线和本地方式二选一。可以在能联网的机器上下载下表的两个文件，按表中名称放到目标服务器的 `$HOME/database_files/`。也可以从另一份成功安装的 `tools/database/` 复制这两个文件。只使用可信来源的文件，脚本会执行其中的 `cbust`。

| 官方下载 | 需要保存的文件名 |
| --- | --- |
| [源码压缩包](https://codeload.github.com/aertslab/create_cisTarget_databases/tar.gz/304d5dc1b15e5c923908a50a1ec291c3faaccf9c) | `create_cisTarget_databases-304d5dc1b15e5c923908a50a1ec291c3faaccf9c.tar.gz` |
| [Cluster-Buster](https://resources.aertslab.org/cistarget/programs/cbust) | `cbust` |

```bash
bash 00_environment/04_install_database_tools.sh "$HOME/database_files"
```

本地方式只解决这两个工具的下载问题。Pixi 的环境安装仍需软件源或包缓存。

## 测试

```bash
bash 00_environment/04_test_database.sh
```

[测试脚本](04_test_database.sh) 读取 [4 条合成序列](../05_tests/database/genes.fa) 和 [2 个 motif 的清单](../05_tests/database/motifs.txt)，调用上游建库脚本和 `cbust`。`-g '^'` 保留模拟基因名，`-t 1` 使用一个进程，`-s 42` 固定同分排序的随机种子。测试不下载软件，不读取真实水稻数据。

[检查程序](../05_tests/database/check_database.py) 对比 Biopython 和 pyfaidx 读取的序列，用 ctxcore 打开排序库，确认两个方向的分数矩阵互为转置，并逐行核对排名与分数。排名从 0 开始。成功时末尾应看到以下内容，分数为本次实测值。

```text
motif_A -> gene_A   rank=0   score=86.30
motif_B -> gene_B   rank=0   score=86.30
PASS  database 建库测试通过，2 个 motif × 4 个模拟基因。结果目录：05_tests/results/database/run_01
```

结果保存在 `05_tests/results/database/run_01/`，共三个 Feather v2 文件。该测试仅验证小规模建库与读回，不能用来判断正式水稻数据库的质量或资源需求。

| 文件名 | 内容 |
| --- | --- |
| `test.genes_vs_motifs.rankings.feather` | 基因排名，ctxcore 读回后每行一个 motif |
| `test.genes_vs_motifs.scores.feather` | 每行一个 motif，每列一个基因的打分 |
| `test.motifs_vs_genes.scores.feather` | 每行一个基因，每列一个 motif 的打分 |

## 复测

再次测试时换用未占用的运行名。名称以英文字母或数字开头，可含下划线和短横线。测试目录已存在时会停止，保留原结果。

```bash
bash 00_environment/04_test_database.sh run_02
```

单独查看已锁定的直接依赖和工具版本时，可分别执行以下命令。如果当前终端找不到 `pixi`，按[第一步](README.md#验证与日常使用)设置搜索路径。

```bash
pixi list --locked -e database --explicit --fields name,version
```

```bash
tools/database/cbust -V
```

## 常见问题与维护

| 现象 | 处理方法 |
| --- | --- |
| 环境或工具目录已存在 | 安装脚本会停止。环境和工具已齐全时直接测试。只有环境时单独安装工具 |
| 清单和锁文件不一致 | 从同一版本取回两个文件。复现时保留随仓库提供的锁文件 |
| 下载超时或中断 | 检查磁盘配额与网络。工具未安装成功时可用本地文件重试。`tools/.database-*` 是未完成的临时目录，脚本不会覆盖它 |
| Pixi 安装中断且留下环境目录 | 保留现场，在另一份干净的仓库副本中重新安装 |
| cbust 提交号变化 | 官方下载地址没有版本号。使用之前保留的可信文件，或在独立副本中验证新版和相应测试结果 |
| 导入 ctxcore 时提示缺少 `pkg_resources` | 本版固定 setuptools 80.8.0。检查是否选到 `database` 以及是否用了配套锁文件。[setuptools 82 起移除了该模块](https://setuptools.pypa.io/en/stable/deprecated/pkg_resources.html) |

维护时在独立副本修改 `[feature.database.dependencies]`，执行 `pixi lock` 并检查差异。更新外部工具时也应单独验证[上游建库方式](https://github.com/aertslab/create_cisTarget_databases/blob/304d5dc1b15e5c923908a50a1ec291c3faaccf9c/README.md)。重新安装后分别测试 `database` 和 `base`。发布源码时包含清单、锁文件、脚本、说明和 `05_tests/database/`，排除环境、下载的工具和测试结果。
