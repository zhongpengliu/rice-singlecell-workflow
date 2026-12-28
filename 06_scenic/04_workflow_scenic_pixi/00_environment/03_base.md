# 03 · 安装和测试 base

`base` 是本项目在 Pixi 中定义的基础环境，负责文件下载、表格处理、压缩、FASTA 检查和 bigWig 信号读写。所有命令均从仓库根目录执行，安装和测试互相独立。

## 准备

- 先完成 [01 安装 Pixi](README.md) 和 [02 核对项目](02_init_pixi.md)。本步在 Linux x86_64、glibc 2.28 和 Pixi 0.82.0 上验证。
- 使用同一版本的 [pixi.toml](../pixi.toml) 和 [pixi.lock](../pixi.lock)。只有第二步的空清单无法安装本环境。
- 需要项目目录的写入权限。首次安装需能访问 conda-forge 和 bioconda，或已有完整的软件包缓存。第一步的离线包只包含 Pixi 主程序。
- 本版锁定 66 个包，压缩包合计约 140 MB。试装时环境目录约 570 MiB，实际新增占用取决于缓存和文件系统。

## 安装

首次安装时运行[安装脚本](03_install_base.sh)。若已有 `.pixi/envs/base/`，可直接进入[测试](#测试)。

```bash
bash 00_environment/03_install_base.sh
```

脚本先用 `pixi list --locked` 核对清单，列出下表中的 11 个直接依赖，然后用 `pixi install --locked -e base` 安装。看到“base 安装完成”后，本步结束。

| 用途 | 本版直接依赖与锁定版本 |
| --- | --- |
| Python 运行环境 | Python 3.12.16 |
| 表格与数值处理 | pandas 2.3.3、NumPy 2.5.5 |
| 读取 YAML | PyYAML 6.0.5（导入名为 `yaml`） |
| 文件获取 | Requests 2.34.2、wget 1.25.0、curl 8.24.0 |
| 版本管理 | Git 2.56.1 |
| 压缩与序列检查 | pigz 2.8、SeqKit 2.14.0 |
| 信号轨道 | pyBigWig 0.3.24，用于第 45、47、52 步 |

默认安装到项目内的 `.pixi/envs/base/`。不用 `conda activate base`。执行 [测试脚本](03_test_base.sh) 时也无需预先激活环境。

## 测试

```bash
bash 00_environment/03_test_base.sh
```

测试会核对 Python、导入库和命令行工具是否来自本项目的 `base`，并打印版本。接着用 pigz 压缩两条模拟 FASTA 序列，让 SeqKit 直接读取压缩数据，再用 pandas、NumPy 和 PyYAML 检查名称和长度（4 bp、8 bp）。

测试无需联网或真实水稻数据，不写结果文件，不安装软件。成功时最后一行显示

```text
PASS  base 环境测试通过，2 条序列共 12 bp。
```

这里检查 pyBigWig 的版本与加载位置。实际读写见[第 52 步](../05_tests/validation/README.md#52a)。旧版已经安装的 base 不包含该模块。升级请在[独立目录](07_management.md#在新目录维护)使用本版配套清单和锁文件重新安装。

## 日常使用

如果终端还不能直接运行 `pixi`，按[第一步的说明](README.md#验证与日常使用)添加当前终端的搜索路径。以下命令任选一条即可。

```bash
pixi list --locked -e base --explicit --fields name,version
```

```bash
pixi run --locked --no-install --offline -e base python -I -B --version
```

```bash
pixi run --locked --no-install --offline -e base seqkit version
```

`-e base` 选择本项目的基础环境。`--locked` 要求清单和锁文件一致，`--no-install` 禁止运行时自动安装，`--offline` 让 Pixi 仅使用本地资源。

## 如果没有通过

| 现象 | 处理方法 |
| --- | --- |
| 提示环境目录已存在 | 安装脚本会返回非零状态并保留旧目录。先单独运行测试，测试通过即可继续使用 |
| 提示缺少文件或 `lock file not up-to-date` | 从同一次提交取回 `pixi.toml` 和 `pixi.lock`。复现时保留原锁文件 |
| 安装中断，测试找不到 Python 或工具 | 先排查软件源访问和磁盘配额。若目录已残留，在另一份全新的仓库副本中重新安装，保留旧目录供排查 |
| 当前系统不支持目标平台 | 本版锁定 `linux-64`，请在 Linux x86_64 服务器上使用 |

## 维护者说明

[清单](../pixi.toml) 的 `[feature.base.dependencies]` 只声明本环境所需的软件，`[environments]` 把它们分配给 `base`。锁文件记录解析后的精确版本及构建。维护时在独立副本中修改清单，单独执行 `pixi lock`，检查差异后再重新安装和测试。公开仓库应包含这两个文件，排除 `.pixi/`。

参考 [Pixi 多环境](https://pixi.prefix.dev/latest/workspace/multi_environment/)、[锁定安装](https://pixi.prefix.dev/latest/reference/cli/pixi/install/) 和 [运行选项](https://pixi.prefix.dev/latest/reference/cli/pixi/run/)。
