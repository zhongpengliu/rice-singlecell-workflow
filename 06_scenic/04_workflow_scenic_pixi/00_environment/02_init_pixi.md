# 02 · 初始化或检查 Pixi 项目

先完成[第一步，安装 Pixi](README.md)。本步使用 Pixi 0.82.0，在 Linux x86_64 服务器上测试。首次创建还会用到 Bash 和 GNU sed。

**从 GitHub 下载的仓库如果已经带有 `pixi.toml`，请保留它。** 同一条命令可以直接读取已有配置。无需再手动运行 `pixi init`，也无需删除锁文件。

## 运行

进入含有 `00_environment/` 的仓库根目录，执行以下命令。不需要传入项目路径。

```bash
bash 00_environment/02_init_pixi.sh
```

[初始化脚本](02_init_pixi.sh) 会先找 `$HOME/.pixi/bin/pixi`，再找 `PATH` 中的 Pixi。项目根目录由脚本所在位置确定，下载目录可以改名。

- **首次创建**时，脚本使用 `pixi init` 生成下面三个文件，统一项目名，并去掉 Pixi 从本机 Git 设置中自动填入的作者信息。
- **已有项目**会显示“已有 pixi.toml，跳过初始化”，随后读取项目名、软件源和平台。已有的依赖、版本和 Git 文件保持原样。

| 根目录的文件 | 作用 |
| --- | --- |
| [pixi.toml](../pixi.toml) | 声明项目名称、版本、软件源和目标平台，后续在此添加软件依赖 |
| [.gitignore](../.gitignore) | 让 Git 忽略项目下的 `.pixi/`，避免把本机环境传到 GitHub |
| [.gitattributes](../.gitattributes) | 设置 Git 对后续 `pixi.lock` 的合并与差异显示方式 |

## 验收

查看前一条命令的输出，再检查文件。以下命令只读。

```bash
ls -l pixi.toml .gitignore .gitattributes
cat pixi.toml
```

本项目首次创建后应有以下设置。

| 检查项 | 预期值 |
| --- | --- |
| `name` | `workflow_scenic` |
| `channels` | 第一项 `conda-forge`，第二项 `bioconda` |
| `platforms` | `linux-64`，即 Linux x86_64 |
| `version` | 空项目初始值为 `0.1.0`，本次候选版清单为 `4.0.0rc1`。Pixi 程序版本另计 |

新项目中的 `[tasks]` 和 `[dependencies]` 为空是正常的。终端显示 `Environment: default` 表示 Pixi 正在读取默认配置。此时尚未安装环境。已有仓库可能包含更多依赖和任务，请以仓库提供的配置为准。

## 遇到报错

- **找不到 Pixi**。回到[第一步](README.md)核对可执行文件路径和权限。
- **发现已有文件并停止**。缺少 `pixi.toml`，但目录里已有 `pixi.lock`、`.pixi/`、`pyproject.toml`、`.gitignore` 或 `.gitattributes` 时，脚本会停止。先确认仓库是否下载完整、路径是否正确。不要为了重跑直接删除这些文件。
- **Pixi 无法解析配置**。按终端提示检查 `pixi.toml` 对应行。脚本不会重写出错的文件。

**到这里停止。** 本步不安装软件包，不创建项目环境或 `pixi.lock`。后续添加依赖时再生成锁文件，并把它与 `pixi.toml` 一起保存在仓库中。

参考 [Pixi 初始化命令](https://pixi.prefix.dev/latest/reference/cli/pixi/init/) 和 [Pixi 锁文件说明](https://pixi.prefix.dev/latest/workspace/lock_file/)。
