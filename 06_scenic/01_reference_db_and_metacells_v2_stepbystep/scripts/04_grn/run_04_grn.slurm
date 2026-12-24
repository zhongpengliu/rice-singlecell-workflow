#!/bin/bash
# 04 GRN：数组作业，一个任务 = 一个种子（parameters.grn.seeds[SLURM_ARRAY_TASK_ID]）。
# 提交（N 个种子、同时最多跑 2 个）：sbatch --array=0-$((N-1))%2 run_04_grn.slurm
#   只跑 1 次：sbatch --array=0 run_04_grn.slurm
# 资源：旧版 793 TF × 34,438 基因 × 2,714 metacell 在 64 核上 47 分钟、峰值 20.8 GB；
#       新版 1,525 TF × 27,979 基因 × 3,520 metacell，计算量约 2 倍。
#       作业 77532（32 worker × 6GB，申请 200G / 8 小时）在 8:00:26 TIMEOUT：两次 worker 因超过 95% 内存预算被重启，临时输出仍为 0 字节。
#       重跑（用户 2026-11-18 批准）：仍 64 CPU、32 worker × 2 线程，每 worker 上限 12GB；申请 400G / 12 小时（Normal 上限）。
# 测试：--export=ALL,CONFIG=<测试 config>（测试 config 的 outputs 必须在 _scratch/）
#SBATCH -J v2_04_grn
#SBATCH -p Normal
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 64
#SBATCH --mem=400G
#SBATCH -t 12:00:00
#SBATCH -o /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/logs/04_grn_%A_%a.out
#SBATCH -e /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/logs/04_grn_%A_%a.err
set -euo pipefail
PY=/public/home/liuzhongpeng/.local/share/mamba/envs/singlecell/bin/python
S=/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/scripts
CONFIG=${CONFIG:-$S/config.yaml}
SING=$($PY $S/config_utils.py "$CONFIG" software.singularity)
IMG=$($PY $S/config_utils.py "$CONFIG" software.pyscenic_image)
I=${SLURM_ARRAY_TASK_ID:?必须用 --array 提交}
# BLAS 单线程，避免与 dask 线程超订
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 HDF5_USE_FILE_LOCKING=FALSE
# dask 临时文件放本作业目录，不放 /tmp
export DASK_TEMPORARY_DIRECTORY=/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/_scratch/dask_tmp/${SLURM_ARRAY_JOB_ID}_${I}
mkdir -p "$DASK_TEMPORARY_DIRECTORY"
echo "start $(date '+%F %T') on $(hostname)  cpus=${SLURM_CPUS_PER_TASK:-?}  mem=${SLURM_MEM_PER_NODE:-?}  run=$I  config=$CONFIG"
$SING exec -B /public $IMG python $S/04_grn/01_run_grn.py --config "$CONFIG" --run-index "$I"
rm -rf "$DASK_TEMPORARY_DIRECTORY"
echo "end $(date '+%F %T')"
