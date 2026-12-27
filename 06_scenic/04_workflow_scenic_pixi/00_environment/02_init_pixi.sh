#!/usr/bin/env bash
# 用法：bash 00_environment/02_init_pixi.sh
# 输入：第一步已安装的 Pixi。只在仓库根目录初始化，不安装软件包。
set -euo pipefail
if (( $# > 0 )); then
    echo "用法：bash 00_environment/02_init_pixi.sh（无需指定目录）" >&2
    exit 2
fi
cd "$(dirname "$0")/.."

# 与第一步一致，优先使用个人目录中的 Pixi。
pixi="$HOME/.pixi/bin/pixi"
if [[ ! -e "$pixi" && ! -L "$pixi" ]]; then
    pixi=$(type -P pixi || true)
fi
if [[ ! -x "$pixi" ]]; then
    echo "找不到可执行的 Pixi，请先运行 bash 00_environment/01_install_pixi.sh" >&2
    exit 1
fi

if [[ -f pixi.toml ]]; then
    echo "已有 pixi.toml，跳过初始化，仅读取现有项目。"
else
    # pixi init 也会写入 .gitignore 和 .gitattributes。遇到已有文件先停止。
    for file in pixi.toml pixi.lock .pixi pyproject.toml .gitignore .gitattributes; do
        if [[ -e "$file" || -L "$file" ]]; then
            echo "发现 $file，已停止。请先核对项目目录，不要覆盖原文件。" >&2
            exit 1
        fi
    done

    "$pixi" init --format pixi --platform linux-64 \
        --channel conda-forge --channel bioconda .

    # 只整理本次新建的文件。项目名称与下载目录无关，也不带本机 Git 邮箱。
    sed -i -e '/^authors = /d' -e 's/^name = .*/name = "workflow_scenic"/' pixi.toml
    printf '/.pixi/\n' > .gitignore
fi

# 核对项目名、软件源顺序和目标平台。读取配置失败时保留 Pixi 的报错。
echo "项目目录：$PWD"
"$pixi" workspace --manifest-path pixi.toml name get
"$pixi" workspace --manifest-path pixi.toml channel list
"$pixi" workspace --manifest-path pixi.toml platform list
