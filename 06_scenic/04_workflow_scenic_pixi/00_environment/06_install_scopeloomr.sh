#!/usr/bin/env bash
# 用法：bash 00_environment/06_install_scopeloomr.sh [官方源码压缩包路径]
# 只安装固定版本的 SCopeLoomR。项目内使用 tools/r/library，不改个人 R 库。
set -euo pipefail
if (( $# > 1 )); then
    echo "用法：bash 00_environment/06_install_scopeloomr.sh [官方源码压缩包路径]" >&2
    exit 2
fi
if (( $# == 1 )); then
    archive=$(realpath -e -- "$1")
    if [[ ! -f "$archive" || ! -r "$archive" ]]; then
        echo "无法读取源码压缩包：$archive" >&2
        exit 1
    fi
fi
cd -P "$(dirname "$0")/.."

pixi="$HOME/.pixi/bin/pixi"
if [[ ! -e "$pixi" && ! -L "$pixi" ]]; then
    pixi=$(type -P pixi || true)
fi
if [[ ! -x "$pixi" || ! -x .pixi/envs/r/bin/R ]]; then
    echo "请先检查 Pixi 和 06_install_r.sh 的安装结果。" >&2
    exit 1
fi
if [[ -e tools/r || -L tools/r ]]; then
    echo "tools/r 已存在，停止安装。可单独运行 bash 00_environment/06_test_r.sh 检查。" >&2
    exit 1
fi

# 源码与原流程的 0.13.0 对齐。先在临时目录安装，成功后才放入正式位置。
"$pixi" lock --check --offline
commit="20f4e0af5ecdbb748a088d52400e24b42ed30a24"
src="SCopeLoomR-$commit"
mkdir -p tools
stage=$(mktemp -d tools/.r-XXXXXXXX)
echo "准备目录：$stage"
if (( $# == 0 )); then
    curl -q -fsSL --proto '=https' --retry 2 --connect-timeout 20 --max-time 300 \
        "https://codeload.github.com/aertslab/SCopeLoomR/tar.gz/$commit" -o "$stage/$src.tar.gz"
else
    cp -- "$archive" "$stage/$src.tar.gz"
fi
tar -xzf "$stage/$src.tar.gz" -C "$stage" "$src"
if ! grep -qx 'Package: SCopeLoomR' "$stage/$src/DESCRIPTION" ||
   ! grep -qx 'Version: 0\.13\.0' "$stage/$src/DESCRIPTION"; then
    echo "包名或版本与 SCopeLoomR 0.13.0 不符，停止安装。" >&2
    exit 1
fi

# 依赖已经由 Pixi 安装。这里不从 CRAN 自动更新或补装包。
mkdir "$stage/library"
export R_PROFILE_USER=/dev/null R_ENVIRON_USER=/dev/null
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
"$pixi" run --locked --no-install --offline -e r R CMD INSTALL \
    --library="$stage/library" "$stage/$src"
mv -nT "$stage" tools/r
if [[ -d "$stage" ]]; then
    echo "tools/r 已存在，未覆盖。" >&2
    exit 1
fi
echo "SCopeLoomR 0.13.0 已安装到 tools/r/library。请单独运行 bash 00_environment/06_test_r.sh"
