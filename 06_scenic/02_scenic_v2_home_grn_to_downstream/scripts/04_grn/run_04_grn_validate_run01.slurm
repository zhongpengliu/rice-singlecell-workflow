#!/bin/bash
#SBATCH -J v2_home_grn_val_run01
#SBATCH -p Normal
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 8
#SBATCH --mem=64G
#SBATCH -t 02:00:00
#SBATCH --chdir=/public/home/liuzhongpeng/scenic_v2_home
#SBATCH -o /public/home/liuzhongpeng/scenic_v2_home/logs/04_grn_val_run01_%j.out
#SBATCH -e /public/home/liuzhongpeng/scenic_v2_home/logs/04_grn_val_run01_%j.err
#
# Official seed-42 / run01 GRN validation. Writes only to
# /public/home/liuzhongpeng/scenic_v2_home/04_grn/02_validation_run01
# Does not overwrite failed 77551 outputs or the accepted edge table.
#
set -euo pipefail
N=/public/home/liuzhongpeng/scenic_v2_home
CONFIG=$N/scripts/config_run01.yaml
RUNNER=$N/scripts/04_grn/02_validate_grn_run01.py
SING=/public/home/liuzhongpeng/miniconda3/envs/singularity/bin/singularity
IMG=/public/home/liuzhongpeng/sif/aertslab-pyscenic-0.12.1.sif
VD=$N/04_grn/02_validation_run01
if [ -e "$VD" ]; then
  echo "validation dir already exists: $VD" >&2
  exit 2
fi
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 HDF5_USE_FILE_LOCKING=FALSE
export PYTHONDONTWRITEBYTECODE=1
export TMPDIR=$N/_scratch/tmp/val_${SLURM_JOB_ID}
export SINGULARITY_TMPDIR=$TMPDIR
export SINGULARITY_CACHEDIR=$N/_scratch/singularity_cache
export XDG_CACHE_HOME=$N/_scratch/cache
export NUMBA_CACHE_DIR=$N/_scratch/numba_cache
mkdir -p "$TMPDIR" "$SINGULARITY_CACHEDIR" "$XDG_CACHE_HOME" "$NUMBA_CACHE_DIR"
export SINGULARITYENV_TMPDIR=$TMPDIR
export SINGULARITYENV_PYTHONDONTWRITEBYTECODE=1
export SINGULARITYENV_XDG_CACHE_HOME=$XDG_CACHE_HOME
export SINGULARITYENV_NUMBA_CACHE_DIR=$NUMBA_CACHE_DIR
echo "start $(date "+%F %T %Z") host=$(hostname) job=${SLURM_JOB_ID:-NA} cpus=${SLURM_CPUS_PER_TASK:-NA} mem=${SLURM_MEM_PER_NODE:-NA} partition=${SLURM_JOB_PARTITION:-NA}"
"$SING" exec -B /public -B /public/share/Work:/public/share/Work:ro --pwd "$N" "$IMG" python "$RUNNER" --config "$CONFIG"
echo "end $(date "+%F %T %Z")"
