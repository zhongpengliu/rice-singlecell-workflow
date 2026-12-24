#!/usr/bin/env bash
#SBATCH --job-name=Rice_GRN_N12
#SBATCH -p Normal
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --cpus-per-task=64
#SBATCH --mem=490G
#SBATCH --time=12:00:00
#SBATCH -o /public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/logs/Rice_GRN_N12.%j.out
#SBATCH -e /public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/logs/Rice_GRN_N12.%j.err

set -euo pipefail

# 只运行当前模块；输入/输出和分析参数从 config.yaml 读取。
# Slurm 的 CPU/内存申请写在上面；修改 YAML 并发数时要同步检查这些资源。
CONFIG="/public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/config.yaml"
PYTHON="/public/home/liuzhongpeng/.local/share/mamba/envs/singlecell/bin/python"
UTIL="/public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/modules/config_utils.py"

# 保留原来的 HDF5/数学库设置，避免文件锁冲突与任务内线程叠加。
export HDF5_USE_FILE_LOCKING=FALSE
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

SINGULARITY=$("${PYTHON}" "${UTIL}" "${CONFIG}" software.singularity)
IMAGE=$("${PYTHON}" "${UTIL}" "${CONFIG}" software.pyscenic_image)
exec "${SINGULARITY}" exec --bind /public:/public "${IMAGE}" \
  python "/public/home/liuzhongpeng/rice_singlecell_atlas/workflow_singlecell/modules/07_grn/run_GRN_16workers_4threads.py" --config "${CONFIG}"
