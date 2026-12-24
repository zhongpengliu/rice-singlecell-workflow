#!/bin/bash
#SBATCH -J v2_home_ctx_run01
#SBATCH -p Fast
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 64
#SBATCH --mem=490G
#SBATCH -t 04:00:00
#SBATCH --chdir=/public/home/liuzhongpeng/scenic_v2_home
#SBATCH -o /public/home/liuzhongpeng/scenic_v2_home/logs/05_ctx_run01_%j.out
#SBATCH -e /public/home/liuzhongpeng/scenic_v2_home/logs/05_ctx_run01_%j.err
#
# 05_ctx for validated seed-42 adjacencies from job 77630 / validation 77644.
# Fast MaxTime=4:00:00; nodes comput[2-8]. Memory request matches the GRN whole-node cap.
# --mem=490G = 501760 MiB, under allocatable ~505142 MiB.
#
# 提交（登录节点，非交互 PATH 可能没有 Slurm）：
#   export PATH=/opt/gridview/slurm/bin:$PATH
#   sbatch /public/home/liuzhongpeng/scenic_v2_home/scripts/05_ctx/run_05_ctx_run01.slurm
#
set -euo pipefail
N=/public/home/liuzhongpeng/scenic_v2_home
CONFIG=$N/scripts/config_ctx_run01.yaml
RUNNER=$N/scripts/05_ctx/01_run_ctx_run01.py
SING=/public/home/liuzhongpeng/miniconda3/envs/singularity/bin/singularity
IMG=/public/home/liuzhongpeng/sif/aertslab-pyscenic-0.12.1.sif
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 HDF5_USE_FILE_LOCKING=FALSE
export PYTHONDONTWRITEBYTECODE=1
export TMPDIR=$N/_scratch/tmp/ctx_${SLURM_JOB_ID}
export DASK_TEMPORARY_DIRECTORY=$N/_scratch/dask_tmp/ctx_${SLURM_JOB_ID}
export SINGULARITY_TMPDIR=$TMPDIR
export SINGULARITY_CACHEDIR=$N/_scratch/singularity_cache
export XDG_CACHE_HOME=$N/_scratch/cache
export NUMBA_CACHE_DIR=$N/_scratch/numba_cache
mkdir -p "$TMPDIR" "$DASK_TEMPORARY_DIRECTORY" "$SINGULARITY_CACHEDIR" "$XDG_CACHE_HOME" "$NUMBA_CACHE_DIR"
export SINGULARITYENV_TMPDIR=$TMPDIR
export SINGULARITYENV_DASK_TEMPORARY_DIRECTORY=$DASK_TEMPORARY_DIRECTORY
export SINGULARITYENV_PYTHONDONTWRITEBYTECODE=1
export SINGULARITYENV_XDG_CACHE_HOME=$XDG_CACHE_HOME
export SINGULARITYENV_NUMBA_CACHE_DIR=$NUMBA_CACHE_DIR
export SINGULARITYENV_HDF5_USE_FILE_LOCKING=FALSE
echo "start $(date '+%F %T %Z') host=$(hostname) job=${SLURM_JOB_ID:-NA} cpus=${SLURM_CPUS_PER_TASK:-NA} mem=${SLURM_MEM_PER_NODE:-NA} partition=${SLURM_JOB_PARTITION:-NA} config=$CONFIG runner=$RUNNER"
if [ ! -f "$CONFIG" ] || [ ! -f "$RUNNER" ]; then
  echo "missing CONFIG or RUNNER" >&2
  exit 2
fi
"$SING" exec -B /public -B /public/share/Work:/public/share/Work:ro --pwd "$N" "$IMG" python "$RUNNER" --config "$CONFIG"
echo "end $(date '+%F %T %Z')"
