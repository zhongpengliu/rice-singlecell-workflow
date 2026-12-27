#!/usr/bin/env bash
# 用法：bash 00_environment/06_test_r.sh [运行名，如 run_02]
# 只跑 R 环境的小型模拟测试。结果保存在 05_tests/results/r/运行名/。
set -euo pipefail
if (( $# > 1 )) || [[ ! ${1-run_01} =~ ^[a-zA-Z0-9][a-zA-Z0-9_-]*$ ]]; then
    echo "用法：bash 00_environment/06_test_r.sh [运行名，如 run_02]" >&2
    exit 2
fi
cd -P "$(dirname "$0")/.."

out="05_tests/results/r/${1-run_01}"
if [[ -e "$out" || -L "$out" ]]; then
    echo "$out 已存在，停止测试。请换一个运行名。" >&2
    exit 1
fi
pixi="$HOME/.pixi/bin/pixi"
if [[ ! -e "$pixi" && ! -L "$pixi" ]]; then
    pixi=$(type -P pixi || true)
fi
if [[ ! -x "$pixi" || ! -x .pixi/envs/r/bin/Rscript ]]; then
    echo "请检查 Pixi 和 06_install_r.sh 的安装结果。" >&2
    exit 1
fi
if [[ ! -s tools/r/library/SCopeLoomR/DESCRIPTION ]]; then
    echo "请先检查 06_install_scopeloomr.sh 的安装结果。" >&2
    exit 1
fi

# 不安装软件、不读取个人 R 启动文件。小型测试限制并行线程。
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export ARROW_NUM_THREADS=1 R_DATATABLE_NUM_THREADS=1
"$pixi" run --locked --no-install --offline -e r Rscript --vanilla 05_tests/r/test_r.R "$out"
