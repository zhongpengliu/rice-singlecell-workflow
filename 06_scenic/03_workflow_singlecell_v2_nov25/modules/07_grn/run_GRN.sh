#!/usr/bin/env bash
# 对照案例01_run_pyscenic_conda.sh的真实GRN命令，不再创建Dask集群。
# 当前仍由workflow在原有pySCENIC SIF内启动，不切换/安装conda环境。
set -euo pipefail

if [[ ${SCENIC_STAGE:-} != 1 || ${SCENIC_GRN_CONFIGURED:-} != 1 || $# -ne 5 ]]; then
    echo "请经workflow.py的07单步事务运行，由run_GRN.py传入5个配置值。" >&2
    exit 64
fi

## inputs
f_loom_grn=$1

## outputs
grn_output=$3

## reference
# 水稻06输出的Rice_expressed_TFs.txt，不是案例人类HGNC表。
f_tfs=$2

## 配置：workers指Pool工作进程数，不是Dask worker×thread。
num_workers=$4
seed=$5

# 延续现有单线程BLAS意图，明确传入cleanenv后的子进程；不是4线程/进程。
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

# SIF静态证据：/opt/venv/bin内确有该脚本，镜像PATH已经包含此目录。
# 运行时若镜像入口缺失则失败，不静默改跑pyscenic grn或下载安装。
if ! command -v arboreto_with_multiprocessing.py >/dev/null 2>&1; then
    echo "配置镜像的PATH内没有arboreto_with_multiprocessing.py，停止。" >&2
    exit 127
fi

#### 1. build GRN
time arboreto_with_multiprocessing.py \
    "$f_loom_grn" \
    "$f_tfs" \
    --method grnboost2 \
    --output "$grn_output" \
    --num_workers "$num_workers" \
    --seed "$seed"
