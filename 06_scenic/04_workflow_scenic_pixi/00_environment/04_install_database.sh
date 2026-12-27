#!/usr/bin/env bash
# 用法：bash 00_environment/04_install_database.sh
# 输入：项目根目录的 pixi.toml 和 pixi.lock。只安装 database 的 Pixi 依赖。
set -euo pipefail
if (( $# > 0 )); then
    echo "用法：bash 00_environment/04_install_database.sh（无需参数）" >&2
    exit 2
fi
cd "$(dirname "$0")/.."

# 与前两步一致，优先使用个人目录中的 Pixi。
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
if [[ -e .pixi/envs/database || -L .pixi/envs/database ]]; then
    echo ".pixi/envs/database 已存在，停止安装。可单独运行 bash 00_environment/04_test_database.sh 检查。" >&2
    exit 1
fi

# 先列出将安装的直接依赖。清单和锁文件不匹配时，在创建环境前停止。
"$pixi" list --manifest-path pixi.toml --locked -e database --explicit --fields name,version
"$pixi" install --manifest-path pixi.toml --locked -e database
echo "database 环境安装完成。外部工具请单独运行 bash 00_environment/04_install_database_tools.sh"
