#!/usr/bin/env bash
# 用法：bash 00_environment/07_status.sh [base|database|pyscenic|r]
# 只读检查项目的锁文件、安装记录和关键入口。看每行 OK 或 FAIL，不运行分析。
set -euo pipefail
if (( $# > 1 )) || [[ $# == 1 && ! $1 =~ ^(base|database|pyscenic|r)$ ]]; then
    echo "用法：bash 00_environment/07_status.sh [base|database|pyscenic|r]" >&2
    exit 2
fi
cd -P "$(dirname "$0")/.."
pixi="$HOME/.pixi/bin/pixi"
if [[ ! -e "$pixi" && ! -L "$pixi" ]]; then
    pixi=$(type -P pixi || true)
fi
if [[ ! -x "$pixi" ]]; then
    echo "找不到 Pixi，请检查 01_install_pixi.sh 的安装结果。" >&2
    exit 1
fi
if [[ ! -s pixi.toml || ! -s pixi.lock ]]; then
    echo "请从同一版本取回 pixi.toml 和 pixi.lock。" >&2
    exit 1
fi
echo "项目 $PWD"
"$pixi" --version
"$pixi" lock --check --offline

# Pixi 列的是锁定包。逐个环境比对本机 conda-meta 中的包名、版本和构建号。
if (( $# == 0 )); then
    set -- base database pyscenic r
fi
failed=0
for name in "$@"; do
    prefix=".pixi/envs/$name"
    if [[ ! -d "$prefix/conda-meta" ]]; then
        echo "FAIL  $name 缺少 $prefix/conda-meta/，请检查安装。" >&2
        failed=1
        continue
    fi
    locked=$("$pixi" list --locked --no-install --color never -e "$name" --fields file-name |
        awk 'NR > 1 {sub(/\.(conda|tar\.bz2)$/, "", $1); print $1 ".json"}' | LC_ALL=C sort)
    actual=$(find "$prefix/conda-meta" -maxdepth 1 -type f -name '*.json' -size +0c -printf '%f\n' | LC_ALL=C sort)
    if [[ -z "$locked" ]] || ! diff -U0 --label pixi.lock --label "$prefix/conda-meta" \
        <(echo "$locked") <(echo "$actual"); then
        echo "FAIL  $name 安装记录不符。减号表示缺少，加号表示多出。" >&2
        failed=1
        continue
    fi

    # 建库工具和 SCopeLoomR 由 04、06 单独安装，不在锁文件内。
    error=""
    case "$name" in
        base)
            [[ -x "$prefix/bin/python" && -x "$prefix/bin/seqkit" ]] || error="请检查 Python 和 SeqKit"
            ;;
        database)
            [[ -x "$prefix/bin/python" ]] || error="请检查 Python"
            [[ -x tools/database/cbust &&
               -s tools/database/create_cisTarget_databases/create_cistarget_motif_databases.py ]] ||
                error="请检查 04_install_database_tools.sh 安装的建库工具"
            ;;
        pyscenic)
            [[ -x "$prefix/bin/python" && -x "$prefix/bin/pyscenic" &&
               -x "$prefix/bin/arboreto_with_multiprocessing.py" ]] || error="请检查 Python、pySCENIC 和 Arboreto"
            ;;
        r)
            [[ -x "$prefix/bin/Rscript" ]] || error="请检查 Rscript"
            desc=tools/r/library/SCopeLoomR/DESCRIPTION
            [[ -s "$desc" ]] && grep -qx 'Version: 0\.13\.0' "$desc" ||
                error="请检查 06_install_scopeloomr.sh 安装的 SCopeLoomR 0.13.0"
            ;;
    esac
    if [[ -n "$error" ]]; then
        echo "FAIL  $name $error" >&2
        failed=1
    else
        echo "OK    $name  $(wc -l <<< "$actual") 条安装记录，关键入口齐全"
    fi
done
exit "$failed"
