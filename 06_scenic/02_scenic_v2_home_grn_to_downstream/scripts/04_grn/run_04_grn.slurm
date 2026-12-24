#!/bin/bash
#SBATCH -J v2_home_grn
#SBATCH -p Normal
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 64
#SBATCH --mem=400G
#SBATCH -t 12:00:00
#SBATCH --chdir=/public/home/liuzhongpeng/scenic_v2_home
#SBATCH -o /public/home/liuzhongpeng/scenic_v2_home/logs/04_grn_%A_%a.out
#SBATCH -e /public/home/liuzhongpeng/scenic_v2_home/logs/04_grn_%A_%a.err
set -euo pipefail
N=/public/home/liuzhongpeng/scenic_v2_home
CONFIG=$N/scripts/config.yaml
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
echo "start $(date '+%F %T %Z') host=$(hostname) cpus=$SLURM_CPUS_PER_TASK config=$CONFIG"
"$SING" exec -B /public -B /public/share/Work:/public/share/Work:ro --pwd "$N" "$IMG" python "$N/scripts/04_grn/01_run_grn.py" --config "$CONFIG" --run-index "$I"
echo "end $(date '+%F %T %Z')"
