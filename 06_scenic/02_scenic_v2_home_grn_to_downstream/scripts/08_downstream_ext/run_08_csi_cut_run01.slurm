#!/bin/bash
#SBATCH -J v2_home_08_csi_cut_run01
#SBATCH -p Fast
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 01:00:00
#SBATCH --chdir=/public/home/liuzhongpeng/scenic_v2_home
#SBATCH -o /public/home/liuzhongpeng/scenic_v2_home/logs/08_csi_cut_run01_%j.out
#SBATCH -e /public/home/liuzhongpeng/scenic_v2_home/logs/08_csi_cut_run01_%j.err
#
# 08 CSI module cut into a NEW directory 05_csi_cut/. Does not overwrite 04_csi_modules.
# Fast MaxTime=4:00:00; nodes comput[2-8] (Fast cannot use comput1). 4 CPU, 16G, 1 hour.
# Uses /public/home/liuzhongpeng/.local/share/mamba/envs/singlecell/bin/Rscript.
# Independent of other 08 jobs. Do not use a Slurm afterok chain.
# Do not submit until the user confirms h=6 / k=4 (or an alternative).
# Required R packages: yaml, ggplot2, pheatmap.
#
# 提交（登录节点，非交互 PATH 可能没有 Slurm）：
#   export PATH=/opt/gridview/slurm/bin:$PATH
#   sbatch /public/home/liuzhongpeng/scenic_v2_home/scripts/08_downstream_ext/run_08_csi_cut_run01.slurm
#
set -euo pipefail
N=/public/home/liuzhongpeng/scenic_v2_home
CONFIG=$N/scripts/config_downstream_ext_csi_cut_run01.yaml
RUNNER=$N/scripts/08_downstream_ext/05_csi_cut_run01.R
RSCRIPT=/public/home/liuzhongpeng/.local/share/mamba/envs/singlecell/bin/Rscript
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 NUMEXPR_NUM_THREADS=4 HDF5_USE_FILE_LOCKING=FALSE
export TMPDIR=$N/_scratch/tmp/08_csi_cut_run01_${SLURM_JOB_ID}
export XDG_CACHE_HOME=$N/_scratch/cache
mkdir -p "$TMPDIR" "$XDG_CACHE_HOME" "$N/logs"
echo "start $(date '+%F %T %Z') host=$(hostname) job=${SLURM_JOB_ID:-NA} cpus=${SLURM_CPUS_PER_TASK:-NA} mem=${SLURM_MEM_PER_NODE:-NA} partition=${SLURM_JOB_PARTITION:-NA} config=$CONFIG runner=$RUNNER"
if [ ! -f "$CONFIG" ] || [ ! -f "$RUNNER" ] || [ ! -x "$RSCRIPT" ]; then
  echo "missing CONFIG, RUNNER, or Rscript" >&2
  exit 2
fi
if [ -e "$N/08_downstream_ext/run_01_seed42/04_csi_modules" ]; then
  echo "04_csi_modules present (will be read, not overwritten)"
fi
if [ -e "$N/08_downstream_ext/run_01_seed42/05_csi_cut" ]; then
  echo "05_csi_cut already exists; the R runner will refuse to overwrite" >&2
  exit 3
fi
"$RSCRIPT" "$RUNNER" "$CONFIG"
echo "end $(date '+%F %T %Z')"
