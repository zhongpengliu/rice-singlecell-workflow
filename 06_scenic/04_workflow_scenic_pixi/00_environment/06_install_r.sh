#!/usr/bin/env bash
# 用法：bash 00_environment/06_install_r.sh
# 输入：项目根目录的 pixi.toml 和 pixi.lock。只安装独立的 R 环境。
set -euo pipefail
if (( $# > 0 )); then
    echo "用法：bash 00_environment/06_install_r.sh（无需参数）" >&2
    exit 2
fi
cd -P "$(dirname "$0")/.."

# 这个 R 构建的启动脚本无法处理路径中的空格，冒号会分隔 R 的包搜索路径。
if [[ "$PWD" == *[[:space:]]* || "$PWD" == *:* ]]; then
    echo "请把项目放在不含空白字符和冒号的路径下，再安装 R。" >&2
    exit 1
fi

# 优先使用个人目录中的 Pixi。
pixi="$HOME/.pixi/bin/pixi"
if [[ ! -e "$pixi" && ! -L "$pixi" ]]; then
    pixi=$(type -P pixi || true)
fi
if [[ ! -x "$pixi" ]]; then
    echo "找不到可执行的 Pixi，请先检查第一步的安装。" >&2
    exit 1
fi

if [[ ! -s pixi.toml || ! -s pixi.lock ]]; then
    echo "缺少 pixi.toml 或 pixi.lock，请从同一版本的仓库取回这两个文件。" >&2
    exit 1
fi
if [[ -e .pixi/envs/r || -L .pixi/envs/r ]]; then
    echo ".pixi/envs/r 已存在，停止安装。请单独检查 SCopeLoomR 和 R 测试结果。" >&2
    exit 1
fi

# 先列出将安装的直接依赖。清单和锁文件不匹配时，在创建环境前停止。
"$pixi" list --manifest-path pixi.toml --locked -e r --explicit --fields name,version
"$pixi" install --manifest-path pixi.toml --locked -e r
"$pixi" run --locked --no-install --offline -e r Rscript --vanilla -e 'cat(R.version.string, "\n")'
echo "R 环境安装完成。请单独运行 bash 00_environment/06_install_scopeloomr.sh"
