#!/usr/bin/env bash
# 用法：bash 00_environment/05_test_pyscenic.sh grn|ctx|aucell|dask [运行名]
# 只执行选中的一项。输入为模拟数据，结果放在 05_tests/results/pyscenic/运行名/。
set -euo pipefail
if (( $# < 1 || $# > 2 )) || [[ ! $1 =~ ^(grn|ctx|aucell|dask)$ || ! ${2-run_01} =~ ^[a-zA-Z0-9][a-zA-Z0-9_-]*$ ]]; then
    echo "用法：bash 00_environment/05_test_pyscenic.sh grn|ctx|aucell|dask [运行名，如 run_02]" >&2
    exit 2
fi
cd "$(dirname "$0")/.."

step=$1
input=05_tests/pyscenic
run="05_tests/results/pyscenic/${2-run_01}"
out="$run/$step"
if [[ -e "$out" || -L "$out" || ( "$step" == grn && ( -e "$run" || -L "$run" ) ) ]]; then
    echo "$run 已有本项输出或同名目录，请保留旧结果，换运行名从 grn 开始。" >&2
    exit 1
fi
if [[ "$step" != grn && ! -s "$run/grn/grn.tsv" ]]; then
    echo "找不到 $run/grn/grn.tsv，请先单独测试 grn。" >&2
    exit 1
fi
if [[ "$step" == aucell && ! -s "$run/ctx/ctx.tsv" ]]; then
    echo "找不到 $run/ctx/ctx.tsv，请先单独测试 ctx。" >&2
    exit 1
fi

pixi="$HOME/.pixi/bin/pixi"
if [[ ! -e "$pixi" && ! -L "$pixi" ]]; then
    pixi=$(type -P pixi || true)
fi
bin=.pixi/envs/pyscenic/bin
if [[ ! -x "$pixi" || ! -x "$bin/python" || ! -x "$bin/pyscenic" || ! -x "$bin/arboreto_with_multiprocessing.py" ]]; then
    echo "请检查 Pixi 和 05_install_pyscenic.sh 的安装结果。" >&2
    exit 1
fi

# 固定使用当前项目的环境。测试不更新软件，不借用外部 Python 包。
"$pixi" lock --check --offline
env_cmd=("$pixi" run --locked --no-install --offline -e pyscenic)
unset PYTHONPATH PYTHONHOME
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMBA_NUM_THREADS=1

if [[ "$step" == grn ]]; then
    mkdir -p 05_tests/results/pyscenic
    mkdir "$run"
else
    mkdir "$out"
fi
loom="$run/grn/cells.loom"
case "$step" in
    grn)
        # 创建模拟输入。沿用原流程的 GRNBoost2 多进程入口，测试只用 1 个 worker。
        "${env_cmd[@]}" python -I -B "$input/make_example.py" "$out"
        # 保持上游脚本和参数。显式 spawn，避免本机默认 fork 在计算完成后阻塞退出。
        "${env_cmd[@]}" python -I -B -c '
import multiprocessing, runpy, sys
multiprocessing.set_start_method("spawn")
runpy.run_path(sys.argv.pop(1), run_name="__main__")
' "$bin/arboreto_with_multiprocessing.py" "$loom" "$input/tfs.txt" \
            --method grnboost2 --num_workers 1 --seed 1 --output "$out/grn.tsv"
        ;;
    ctx)
        # 模拟库仅有 90 个基因，排名范围取前 50，进行实际 motif 筛选。
        "${env_cmd[@]}" pyscenic ctx "$run/grn/grn.tsv" "$run/grn/toy.genes_vs_motifs.rankings.feather" \
            --annotations_fname "$input/motifs.tbl" --expression_mtx_fname "$loom" \
            --mode dask_multiprocessing --num_workers 1 --rank_threshold 50 \
            --auc_threshold 0.05 --nes_threshold 3.0 --min_genes 20 --output "$out/ctx.tsv"
        ;;
    aucell)
        # 读取完整 ctx 结果，输出细胞 × 调控子的活性矩阵。
        "${env_cmd[@]}" pyscenic aucell "$loom" "$run/ctx/ctx.tsv" \
            --num_workers 1 --seed 1 --auc_threshold 0.05 --output "$out/auc.csv"
        ;;
    dask)
        # 可选对照。用同一输入和种子另跑 pyscenic grn，不改动主测试结果。
        "${env_cmd[@]}" pyscenic grn "$loom" "$input/tfs.txt" \
            --method grnboost2 --num_workers 1 --seed 1 --output "$out/grn.tsv"
        ;;
esac

# 只核对本项产物。检查通过后查看末行 PASS 和结果位置。
"${env_cmd[@]}" python -I -B "$input/check_result.py" "$step" "$run"
