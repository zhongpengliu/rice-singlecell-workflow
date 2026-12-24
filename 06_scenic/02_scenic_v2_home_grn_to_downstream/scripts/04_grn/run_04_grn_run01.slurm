#!/bin/bash
#SBATCH -J v2_home_grn_run01
#SBATCH -p Normal
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 64
#SBATCH --mem=490G
#SBATCH -t 12:00:00
#SBATCH --chdir=/public/home/liuzhongpeng/scenic_v2_home
#SBATCH -o /public/home/liuzhongpeng/scenic_v2_home/logs/04_grn_run01_%A_%a.out
#SBATCH -e /public/home/liuzhongpeng/scenic_v2_home/logs/04_grn_run01_%A_%a.err
#
# 待审脚本，尚未提交、尚未拷到服务器。
#
# 资源依据（2026-11-19 只读核查）：
#   Normal 分区 MaxTime=12:00:00，不支持 24h。
#   节点 comput[1-8]：CPUTot=64，RealMemory=515382 MiB（503.30 GiB），
#   MemSpecLimit=10240 MiB，可分配约 505142 MiB（493.30 GiB）。
#   --mem=490G = 501760 MiB，低于可分配上限，给 OS/调度器留余量。
#   不要申请 --mem=500G（512000 MiB > 505142 MiB，可能无法调度）。
#
# 若改用更保守的 8 worker × 52GiB（预计回归阶段更接近 12h），请把上面改成：
#   #SBATCH -p Low
#   #SBATCH -t 24:00:00
#   并把 config_run01.yaml 中 dask_n_workers 改为 8、dask_memory_limit 改为 52GiB。
#   Low 分区 MaxTime=10-01:00:00，同一组节点，PriorityTier 较低（6000 vs Normal 的 9000）。
#
# 提交（登录节点，非交互 PATH 可能没有 Slurm）：
#   export PATH=/opt/gridview/slurm/bin:$PATH
#   sbatch --array=0 /public/home/liuzhongpeng/scenic_v2_home/scripts/04_grn/run_04_grn_run01.slurm
#
set -euo pipefail
N=/public/home/liuzhongpeng/scenic_v2_home
CONFIG=$N/scripts/config_run01.yaml
RUNNER=$N/scripts/04_grn/01_run_grn_run01.py
SING=/public/home/liuzhongpeng/miniconda3/envs/singularity/bin/singularity
IMG=/public/home/liuzhongpeng/sif/aertslab-pyscenic-0.12.1.sif
I=${SLURM_ARRAY_TASK_ID:?must use array 0}
[ "$I" = 0 ] || exit 1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 HDF5_USE_FILE_LOCKING=FALSE
export PYTHONDONTWRITEBYTECODE=1
export TMPDIR=$N/_scratch/tmp/${SLURM_ARRAY_JOB_ID}_$I
export DASK_TEMPORARY_DIRECTORY=$N/_scratch/dask_tmp/${SLURM_ARRAY_JOB_ID}_$I
export SINGULARITY_TMPDIR=$TMPDIR SINGULARITY_CACHEDIR=$N/_scratch/singularity_cache
export XDG_CACHE_HOME=$N/_scratch/cache NUMBA_CACHE_DIR=$N/_scratch/numba_cache
mkdir -p "$TMPDIR" "$DASK_TEMPORARY_DIRECTORY" "$SINGULARITY_CACHEDIR" "$XDG_CACHE_HOME" "$NUMBA_CACHE_DIR"
# Explicit shared tree read-only; HOME and new working tree writable.
export SINGULARITYENV_TMPDIR=$TMPDIR
export SINGULARITYENV_DASK_TEMPORARY_DIRECTORY=$DASK_TEMPORARY_DIRECTORY
export SINGULARITYENV_PYTHONDONTWRITEBYTECODE=1
export SINGULARITYENV_XDG_CACHE_HOME=$XDG_CACHE_HOME
export SINGULARITYENV_NUMBA_CACHE_DIR=$NUMBA_CACHE_DIR
echo "start $(date '+%F %T %Z') host=$(hostname) cpus=${SLURM_CPUS_PER_TASK:-NA} mem=${SLURM_MEM_PER_NODE:-NA} partition=${SLURM_JOB_PARTITION:-NA} config=$CONFIG runner=$RUNNER"
if [ ! -f "$CONFIG" ] || [ ! -f "$RUNNER" ]; then
  echo "missing CONFIG or RUNNER; this review script has not been copied to the server" >&2
  exit 2
fi
"$SING" exec -B /public -B /public/share/Work:/public/share/Work:ro --pwd "$N" "$IMG" python "$RUNNER" --config "$CONFIG" --run-index "$I"
echo "end $(date '+%F %T %Z')"
