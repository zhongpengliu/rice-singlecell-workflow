#!/usr/bin/env bash
# 每次只执行指定的一项。模拟结果在 05_tests/results/环境名/运行名/，查看末行 PASS。
# 例：bash 00_environment/07_test.sh pyscenic grn run_02
set -euo pipefail
cd -P "$(dirname "$0")/.."

# 让原测试负责参数、前置文件和防覆盖检查，直接返回相同的退出状态。
case "${1-}" in
    base)     exec bash 00_environment/03_test_base.sh "${@:2}" ;;
    database) exec bash 00_environment/04_test_database.sh "${@:2}" ;;
    pyscenic) exec bash 00_environment/05_test_pyscenic.sh "${@:2}" ;;
    r)        exec bash 00_environment/06_test_r.sh "${@:2}" ;;
    loom)
        # 仅用 pySCENIC 读回已有 R 测试结果，不重新运行 R。
        if (( $# != 2 )) || [[ ! $2 =~ ^[a-zA-Z0-9][a-zA-Z0-9_-]*$ ]]; then
            echo "用法：bash 00_environment/07_test.sh loom 运行名" >&2
            exit 2
        fi
        pixi="$HOME/.pixi/bin/pixi"
        if [[ ! -e "$pixi" && ! -L "$pixi" ]]; then
            pixi=$(type -P pixi || true)
        fi
        if [[ ! -x "$pixi" || ! -x .pixi/envs/pyscenic/bin/python ]]; then
            echo "请检查 Pixi 和 05_install_pyscenic.sh 的安装结果。" >&2
            exit 1
        fi
        exec "$pixi" run --locked --no-install --offline -e pyscenic python -I -B \
            05_tests/r/check_loom.py "05_tests/results/r/$2"
        ;;
    *)
        echo "用法：bash 00_environment/07_test.sh base | database [运行名] | pyscenic grn|ctx|aucell|dask [运行名] | r [运行名] | loom 运行名" >&2
        exit 2
        ;;
esac
