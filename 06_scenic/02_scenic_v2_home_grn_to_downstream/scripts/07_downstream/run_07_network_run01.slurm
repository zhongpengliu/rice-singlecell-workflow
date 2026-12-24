#!/bin/bash
#SBATCH -J v2_home_network_run01
#SBATCH -p Fast
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH -t 01:00:00
#SBATCH --chdir=/public/home/liuzhongpeng/scenic_v2_home
#SBATCH -o /public/home/liuzhongpeng/scenic_v2_home/logs/07_network_run01_%j.out
#SBATCH -e /public/home/liuzhongpeng/scenic_v2_home/logs/07_network_run01_%j.err
#
# 07-3 default max-set TF-target network. Depends on finished 07-2 summary.
# Fast MaxTime=4:00:00; nodes comput[2-8]. Light job: 1 CPU, 16G, 1 hour.
# Uses /public/home/liuzhongpeng/.local/share/mamba/envs/singlecell/bin/Rscript.
# network_regulon is null (first by n_targets desc, name asc). Do not submit the example-network job.
# Do not submit until 07-2 has ExitCode 0:0. Do not use a Slurm afterok chain.
#
# 提交（登录节点，非交互 PATH 可能没有 Slurm）：
#   export PATH=/opt/gridview/slurm/bin:$PATH
#   sbatch /public/home/liuzhongpeng/scenic_v2_home/scripts/07_downstream/run_07_network_run01.slurm
#
set -euo pipefail
N=/public/home/liuzhongpeng/scenic_v2_home
CONFIG=$N/scripts/config_downstream_run01.yaml
RUNNER=$N/scripts/07_downstream/02_plot_TF_network_run01.R
RSCRIPT=/public/home/liuzhongpeng/.local/share/mamba/envs/singlecell/bin/Rscript
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 HDF5_USE_FILE_LOCKING=FALSE
export TMPDIR=$N/_scratch/tmp/network_${SLURM_JOB_ID}
export XDG_CACHE_HOME=$N/_scratch/cache
mkdir -p "$TMPDIR" "$XDG_CACHE_HOME"
echo "start $(date '+%F %T %Z') host=$(hostname) job=${SLURM_JOB_ID:-NA} cpus=${SLURM_CPUS_PER_TASK:-NA} mem=${SLURM_MEM_PER_NODE:-NA} partition=${SLURM_JOB_PARTITION:-NA} config=$CONFIG runner=$RUNNER"
if [ ! -f "$CONFIG" ] || [ ! -f "$RUNNER" ] || [ ! -x "$RSCRIPT" ]; then
  echo "missing CONFIG, RUNNER, or Rscript" >&2
  exit 2
fi
"$RSCRIPT" "$RUNNER" "$CONFIG"
echo "end $(date '+%F %T %Z')"
