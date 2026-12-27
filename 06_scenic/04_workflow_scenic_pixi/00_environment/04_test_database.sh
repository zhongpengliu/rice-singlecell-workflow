#!/usr/bin/env bash
# 用法：bash 00_environment/04_test_database.sh [运行名]
# 4 条模拟序列 × 2 个 motif。只做小型建库验收，不读取正式数据。
set -euo pipefail
if (( $# > 1 )) || [[ ! ${1-run_01} =~ ^[a-zA-Z0-9][a-zA-Z0-9_-]*$ ]]; then
    echo "用法：bash 00_environment/04_test_database.sh [运行名，如 run_02]" >&2
    exit 2
fi
cd "$(dirname "$0")/.."

pixi="$HOME/.pixi/bin/pixi"
if [[ ! -e "$pixi" && ! -L "$pixi" ]]; then
    pixi=$(type -P pixi || true)
fi

input=05_tests/database
out="05_tests/results/database/${1-run_01}"
builder=tools/database/create_cisTarget_databases/create_cistarget_motif_databases.py
cbust=tools/database/cbust

if [[ -e "$out" || -L "$out" ]]; then
    echo "$out 已存在，停止测试。请换用新的运行名。" >&2
    exit 1
fi
if [[ ! -x "$pixi" || ! -x .pixi/envs/database/bin/python ]]; then
    echo "请先检查 Pixi 和 04_install_database.sh 的安装结果。" >&2
    exit 1
fi
if [[ ! -s "$builder" || ! -x "$cbust" ]]; then
    echo "请先检查 04_install_database_tools.sh 的安装结果。" >&2
    exit 1
fi

# 先检查锁文件和直接依赖，再新建本次测试目录。
"$pixi" list --locked -e database --explicit --fields name,version
mkdir -p 05_tests/results/database
mkdir "$out"

# -g '^' 保留 FASTA 中的基因名，-t 1 单进程，-s 42 固定同分排序种子。
# -E -s 隔离外部 Python 包，同时允许上游脚本导入同目录的模块。
"$pixi" run --locked --no-install --offline -e database python -E -s -B "$builder" \
    --cbust "$cbust" -f "$input/genes.fa" -M "$input/motifs" -m "$input/motifs.txt" \
    -o "$out/test" -g '^' -t 1 -s 42

# 读回本次生成的三个 Feather 文件。只有通过检查才输出 PASS。
"$pixi" run --locked --no-install --offline -e database python -I -B \
    "$input/check_database.py" "$out"
