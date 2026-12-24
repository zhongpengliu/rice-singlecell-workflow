#!/usr/bin/env bash
#SBATCH --job-name=Rice_GRN_N12
#SBATCH -p Normal
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --cpus-per-task=64
#SBATCH --mem=490G
#SBATCH --time=12:00:00
#SBATCH -o logs/Rice_GRN_N12.%j.out
#SBATCH -e logs/Rice_GRN_N12.%j.err

set -euo pipefail

# 只运行当前模块；输入/输出和分析参数从 config.yaml 读取。
# Slurm 的 CPU/内存申请写在上面；修改 YAML 并发数时要同步检查这些资源。
CONFIG="${1:-$PWD/config.yaml}"
ROOT="$(dirname "$CONFIG")"
UTIL="$ROOT/modules/config_utils.py"
PYTHON=python3  # 从已激活、含 PyYAML 的环境提交

"$PYTHON" "$UTIL" "$CONFIG" --check-cpus grn "$SLURM_CPUS_PER_TASK"

# 保留原来的 HDF5/数学库设置，避免文件锁冲突与任务内线程叠加。
export HDF5_USE_FILE_LOCKING=FALSE
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

SINGULARITY=$("${PYTHON}" "${UTIL}" "${CONFIG}" software.singularity)
IMAGE=$("${PYTHON}" "${UTIL}" "${CONFIG}" software.pyscenic_image)
BIND=$("$PYTHON" "$UTIL" "$CONFIG" container_bind)
exec "${SINGULARITY}" exec --bind "$BIND" "${IMAGE}" \
  python "${ROOT}/modules/07_grn/run_GRN_16workers_4threads.py" --config "${CONFIG}"
