#!/usr/bin/env bash
# 用法：bash 00_environment/04_install_database_tools.sh [官方文件所在目录]
# 只安装建库脚本和 cbust 到 tools/database/。不改 Pixi 环境，不自动测试。
set -euo pipefail
if (( $# > 1 )); then
    echo "用法：bash 00_environment/04_install_database_tools.sh [官方文件所在目录]" >&2
    exit 2
fi

# 本地文件按运行命令时的位置解析，项目路径由脚本所在位置确定。
if (( $# == 1 )); then
    source_dir=$(cd -- "$1" && pwd)
fi
cd "$(dirname "$0")/.."

commit="304d5dc1b15e5c923908a50a1ec291c3faaccf9c"
source_name="create_cisTarget_databases-$commit"
target=tools/database
if [[ -e "$target" || -L "$target" ]]; then
    echo "$target 已存在，停止安装，不覆盖已有工具。" >&2
    exit 1
fi

if (( $# == 1 )) && [[ ! -s "$source_dir/$source_name.tar.gz" || ! -s "$source_dir/cbust" ]]; then
    echo "离线目录需要 $source_name.tar.gz 和 cbust。" >&2
    exit 1
fi

# 先下载到临时目录，避免网络中断时留下不完整的正式目录。
mkdir -p tools
stage=$(mktemp -d tools/.database-XXXXXXXX)
echo "工具准备目录：$stage"
if (( $# == 0 )); then
    echo "下载 create_cisTarget_databases $commit"
    curl -q -fsSL --proto '=https' --retry 2 --connect-timeout 20 --max-time 300 \
        "https://codeload.github.com/aertslab/create_cisTarget_databases/tar.gz/$commit" \
        -o "$stage/$source_name.tar.gz"
    echo "下载 Cluster-Buster"
    curl -q -fsSL --proto '=https' --retry 2 --connect-timeout 20 --max-time 300 \
        "https://resources.aertslab.org/cistarget/programs/cbust" -o "$stage/cbust"
else
    cp -- "$source_dir/$source_name.tar.gz" "$source_dir/cbust" "$stage/"
fi
tar -xzf "$stage/$source_name.tar.gz" -C "$stage" "$source_name"

# 官方 cbust 下载地址没有版本号，核对程序报告的提交号。
chmod 755 "$stage/cbust"
version=$("$stage/cbust" -V 2>&1)
echo "$version"
if [[ "$version" != *"commit: 5911cd6"* || ! -s "$stage/$source_name/create_cistarget_motif_databases.py" ]]; then
    echo "cbust 版本或建库脚本不符合预期，已停止。" >&2
    exit 1
fi

mv "$stage/$source_name" "$stage/create_cisTarget_databases"
mv -nT "$stage" "$target"
if [[ -d "$stage" ]]; then
    echo "$target 已存在，未覆盖。" >&2
    exit 1
fi
echo "建库工具已安装到 $target。请单独运行 bash 00_environment/04_test_database.sh"
