# 01 · 安装和使用 Pixi

[项目首页](../README.md) · [快速入门](../QUICKSTART.md) · [步骤依赖](../WORKFLOW.md#步骤依赖) · [环境管理](07_management.md)

Pixi 用来管理后续分析所需的软件。完成这一步，你会得到一个能在服务器上运行的 `pixi` 命令。脚本只处理 Pixi 本身，运行结束后停止。

## 开始前

在服务器上进入含有 `00_environment/` 的仓库根目录。仓库可以放在任意位置，无需把安装路径改成作者的目录。

```bash
uname -sm
ls 00_environment/01_install_pixi.sh
```

- 适用于 Linux。已在 `Linux x86_64` 实测。脚本也提供 `Linux aarch64` 的官方下载地址，尚未在 ARM 服务器实测。
- 需要 Bash、GNU tar、gzip 和常用 GNU coreutils 工具。在线下载还需要 curl。无需管理员权限。
- 新安装需要当前用户能在 `$HOME/.pixi/bin/` 创建和执行文件。脚本不会改动 `~/.bashrc` 或 `~/.profile`。

## 安装或检查已有版本

在能访问 GitHub 的服务器上执行下面这一条命令。已有 Pixi 的服务器也使用这条命令，检查到已有安装时无需联网。

```bash
bash 00_environment/01_install_pixi.sh
```

在线安装使用 HTTPS 和 HTTP/1.1，连接超时 20 秒，总时限 900 秒。连续 120 秒速度低于每秒 1 字节时也会退出。中断后不会安装不完整的文件，确认网络正常后可单独重试，或使用下方的官方本地包。后续四个软件环境仍需访问软件源或使用预先准备的缓存。

脚本优先查找 `$HOME/.pixi/bin/pixi`，再检查 `PATH` 中的 Pixi。

| 终端提示 | 含义 |
| --- | --- |
| `安装完成` | 从官方发布包安装了 Pixi 0.82.0，下一行显示版本 |
| `已有 Pixi 路径` 并显示版本 | 沿用现有文件，不升级、不降级。若版本不同，请保留实际版本信息，本项目只测试过 0.82.0 |
| `无法运行已有 Pixi` | 原文件保留。请检查提示中的路径、执行权限或软链接 |
| `安装失败` | 检查上方的具体报错。若下载超时或不完整，改用下面的离线方式 |

成功后直接跳到[验证与日常使用](#验证与日常使用)。

## 离线安装

当服务器无法访问 GitHub 时，在能联网的电脑上，按照**服务器**的 `uname -sm` 输出选择官方压缩包。下载后原样上传到服务器的个人主目录，无需解压。

| 服务器架构 | Pixi 0.82.0 官方压缩包 |
| --- | --- |
| `Linux x86_64` | [pixi-x86_64-unknown-linux-musl.tar.gz](https://github.com/prefix-dev/pixi/releases/download/v0.82.0/pixi-x86_64-unknown-linux-musl.tar.gz) |
| `Linux aarch64` | [pixi-aarch64-unknown-linux-musl.tar.gz](https://github.com/prefix-dev/pixi/releases/download/v0.82.0/pixi-aarch64-unknown-linux-musl.tar.gz) |

只使用可信的[官方发布包](https://github.com/prefix-dev/pixi/releases/tag/v0.82.0)。脚本会运行包中的程序以核对版本。仍在仓库根目录执行下面的命令，传入文件路径后不会联网。

```bash
bash 00_environment/01_install_pixi.sh "$HOME/pixi-$(uname -m)-unknown-linux-musl.tar.gz"
```

## 验证与日常使用

新安装或沿用默认路径时，在服务器上运行下面两条命令。

```bash
"$HOME/.pixi/bin/pixi" --version
"$HOME/.pixi/bin/pixi" info
```

预期第一条输出 `pixi 0.82.0`。第二条查看 `Platform`，x86_64 服务器应为 `linux-64`。此时没有创建项目环境，查看系统信息即可。

如果脚本沿用了其他路径的 Pixi，使用脚本打印的实际路径，或运行 `command -v pixi` 确认后直接使用 `pixi --version` 和 `pixi info`。

如果默认路径能运行、直接输入 `pixi` 却提示 `command not found`，可在**当前终端**临时添加安装路径。

```bash
export PATH="$HOME/.pixi/bin:$PATH"
command -v pixi
pixi --version
pixi --help
```

重新登录后可继续用完整路径，无需重复安装。批处理脚本也可以使用完整路径，避免依赖交互式终端的设置。

**到这里停止。** 本步不创建 `pixi.toml`、`pixi.lock` 或项目环境，不安装 R、Python 或 pySCENIC，不提交计算作业。
