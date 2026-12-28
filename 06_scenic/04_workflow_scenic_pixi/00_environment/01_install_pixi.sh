#!/usr/bin/env bash
# 用法：bash 00_environment/01_install_pixi.sh [官方 Linux 压缩包路径]
# 只安装 Pixi。结束时核对输出的路径和版本。
set -euo pipefail

version=0.82.0
bin="$HOME/.pixi/bin"
pixi="$bin/pixi"

if (( $# > 1 )); then
    echo "用法：bash $0 [官方 Linux 压缩包路径]" >&2
    exit 2
fi

# SSH 登录时 PATH 可能不含 ~/.pixi/bin。已有安装一律保留。
if [[ ! -e "$pixi" && ! -L "$pixi" ]]; then
    pixi=$(type -P pixi || true)
fi
if [[ -n "$pixi" ]]; then
    echo "已有 Pixi 路径，保留原文件：$pixi"
    if ! current=$("$pixi" --version); then
        echo "无法运行已有 Pixi，请先检查文件和执行权限。" >&2
        exit 1
    fi
    echo "$current"
    if [[ "$current" != "pixi $version" ]]; then
        echo "本项目测试版本为 $version，本次没有切换版本。"
    fi
    exit 0
fi

# 无参数时在线下载。传入本地压缩包时全程离线。
case "$(uname -sm)" in
    "Linux x86_64"|"Linux aarch64") arch=$(uname -m) ;;
    *) echo "此脚本仅支持 Linux x86_64 和 aarch64。" >&2; exit 1 ;;
esac
url="https://github.com/prefix-dev/pixi/releases/download/v$version/pixi-$arch-unknown-linux-musl.tar.gz"

if (( $# == 1 )) && [[ ! -f "$1" || ! -r "$1" ]]; then
    echo "无法读取离线压缩包：$1" >&2
    exit 1
fi

read_archive() {
    if (( $# == 1 )); then
        cat -- "$1"
    else
        curl -q -fL --http1.1 --speed-limit 1 --speed-time 120 --proto '=https' --connect-timeout 20 --max-time 900 "$url"
    fi
}

# 只解出 pixi。下载、解压和版本检查成功后才安装，ln -T 不覆盖已有文件。
mkdir -p "$bin"
candidate=$(mktemp "$bin/.pixi.XXXXXXXX")
echo "准备安装 Pixi $version 到 $bin/pixi"
if read_archive "$@" | tar -xzOf - pixi > "$candidate" &&
   chmod 755 "$candidate" &&
   current=$("$candidate" --version) &&
   [[ "$current" == "pixi $version" ]] &&
   ln -T "$candidate" "$bin/pixi"; then
    rm -- "$candidate"
    echo "安装完成：$bin/pixi"
    "$bin/pixi" --version
else
    rm -- "$candidate"
    echo "安装失败。请检查权限、网络或使用官方 $arch 版 Pixi $version 压缩包。" >&2
    exit 1
fi
