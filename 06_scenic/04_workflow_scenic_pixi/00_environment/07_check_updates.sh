#!/usr/bin/env bash
# 用法：bash 00_environment/07_check_updates.sh base [软件包名]
# 联网预览一个环境在现有版本范围内的变化。只看终端输出，不写锁文件、不安装。
set -euo pipefail
if (( $# < 1 || $# > 2 )) || [[ ! $1 =~ ^(base|database|pyscenic|r)$ ||
    ( $# == 2 && ! $2 =~ ^[a-zA-Z0-9_][a-zA-Z0-9._-]*$ ) ]]; then
    echo "用法：bash 00_environment/07_check_updates.sh base|database|pyscenic|r [软件包名]" >&2
    exit 2
fi
cd -P "$(dirname "$0")/.."
pixi="$HOME/.pixi/bin/pixi"
if [[ ! -e "$pixi" && ! -L "$pixi" ]]; then
    pixi=$(type -P pixi || true)
fi
if [[ ! -x "$pixi" || ! -s pixi.toml || ! -s pixi.lock ]]; then
    echo "请先检查 Pixi、pixi.toml 和 pixi.lock。" >&2
    exit 1
fi
"$pixi" lock --check --offline
echo "仅预览 $1 的更新，不改变现有环境。"
"$pixi" update --dry-run --no-install -e "$1" "${@:2}"
