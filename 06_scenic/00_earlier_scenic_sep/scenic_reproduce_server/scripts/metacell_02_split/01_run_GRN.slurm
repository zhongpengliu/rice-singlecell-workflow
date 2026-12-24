#!/usr/bin/env bash
#SBATCH --job-name=Rice_GRN_16x4
#SBATCH -p Low
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --cpus-per-task=64
#SBATCH --mem=490G
#SBATCH --time=7-00:00:00
#SBATCH -o /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/logs/metacell_02_split/grn.%j.out
#SBATCH -e /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/logs/metacell_02_split/grn.%j.err

set -euo pipefail

source /public/home/liuzhongpeng/miniconda3/etc/profile.d/conda.sh
conda activate /public/home/liuzhongpeng/miniconda3/envs/singularity

# 功能：根据 metacell 表达量推断候选 TF—靶基因关系。
# 输入：input_metacells 中的 loom 和 Rice_motif_supported_TFs.txt。
# 输出：results_metacells/01_GRNBoost2_adjacencies.tsv。
SCENIC="/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce"
IMAGE="/public/home/liuzhongpeng/sif/aertslab-pyscenic-0.12.1.sif"
SCRIPT="${SCENIC}/scripts/metacell_02_split/run_GRN_16workers_4threads.py"
ADJACENCIES="${SCENIC}/results_metacells/01_GRNBoost2_adjacencies.tsv"

mkdir -p "${SCENIC}/results_metacells"

export HDF5_USE_FILE_LOCKING=FALSE
# 任务线程由 Dask 的 threads_per_worker=4 设置。
# 下面三个变量限制数学库内部线程，避免每个任务再启动额外线程。
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

# 沿用原脚本：已有非空邻接表时跳过，不重复运行 GRN。
if [[ ! -s "${ADJACENCIES}" ]]; then
  time singularity exec --bind /public:/public "${IMAGE}" \
    python "${SCRIPT}"
fi

# 输出为空时让 Slurm 作业失败，阻止 afterok 依赖启动 ctx。
if [[ ! -s "${ADJACENCIES}" ]]; then
  echo "错误：GRNBoost2 没有生成非空邻接表。" >&2
  exit 1
fi

echo "GRN 邻接表：${ADJACENCIES}"
