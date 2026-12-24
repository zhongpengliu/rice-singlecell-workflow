#!/bin/bash
#SBATCH -J v2_home_08_vd_run01
#SBATCH -p Fast
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 01:00:00
#SBATCH --chdir=/public/home/liuzhongpeng/scenic_v2_home
#SBATCH -o /public/home/liuzhongpeng/scenic_v2_home/logs/08_vd_run01_%j.out
#SBATCH -e /public/home/liuzhongpeng/scenic_v2_home/logs/08_vd_run01_%j.err
#
# 08-2 variance decomposition (organ + cell_type + replicate) on metacell RAS.
# Fast MaxTime=4:00:00; nodes comput[2-8]. 4 CPU, 16G, 1 hour (133 LMMs).
# Uses /public/home/liuzhongpeng/.local/share/mamba/envs/singlecell/bin/Rscript.
# Independent of other 08 jobs. Do not use a Slurm afterok chain.
# Zero-variance patch rerun: do NOT let this script move directories.
# After user confirmation, manually backup then submit:
#   SRC=/public/home/liuzhongpeng/scenic_v2_home/08_downstream_ext/run_01_seed42
#   mv "$SRC/02_variance_decomposition" \
#      "$SRC/02_variance_decomposition.bak_20261202_005006_job87000"
#   export PATH=/opt/gridview/slurm/bin:$PATH
#   sbatch /public/home/liuzhongpeng/scenic_v2_home/scripts/08_downstream_ext/run_08_vd_run01.slurm
# Do not overwrite 01/03/04. Do not start this job until the backup exists
# and 02_variance_decomposition is absent. Fast cannot use comput1.
# Required R packages: yaml, ggplot2, lme4.
#
# 提交（登录节点，非交互 PATH 可能没有 Slurm）：
#   export PATH=/opt/gridview/slurm/bin:$PATH
#   sbatch /public/home/liuzhongpeng/scenic_v2_home/scripts/08_downstream_ext/run_08_vd_run01.slurm
#
set -euo pipefail
N=/public/home/liuzhongpeng/scenic_v2_home
CONFIG=$N/scripts/config_downstream_ext_run01.yaml
RUNNER=$N/scripts/08_downstream_ext/02_variance_decomposition_run01.R
RSCRIPT=/public/home/liuzhongpeng/.local/share/mamba/envs/singlecell/bin/Rscript
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 NUMEXPR_NUM_THREADS=4 HDF5_USE_FILE_LOCKING=FALSE
export TMPDIR=$N/_scratch/tmp/08_vd_run01_${SLURM_JOB_ID}
export XDG_CACHE_HOME=$N/_scratch/cache
mkdir -p "$TMPDIR" "$XDG_CACHE_HOME" "$N/logs"
echo "start $(date '+%F %T %Z') host=$(hostname) job=${SLURM_JOB_ID:-NA} cpus=${SLURM_CPUS_PER_TASK:-NA} mem=${SLURM_MEM_PER_NODE:-NA} partition=${SLURM_JOB_PARTITION:-NA} config=$CONFIG runner=$RUNNER"
if [ ! -f "$CONFIG" ] || [ ! -f "$RUNNER" ] || [ ! -x "$RSCRIPT" ]; then
  echo "missing CONFIG, RUNNER, or Rscript" >&2
  exit 2
fi
"$RSCRIPT" "$RUNNER" "$CONFIG"
echo "end $(date '+%F %T %Z')"
