#!/usr/bin/env bash
#SBATCH --job-name=Rice_MC_AUCell
#SBATCH -p Low
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --cpus-per-task=64
#SBATCH --mem=490G
#SBATCH --time=7-00:00:00
#SBATCH -o /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/logs/metacell_02_split/aucell.%j.out
#SBATCH -e /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/logs/metacell_02_split/aucell.%j.err

set -euo pipefail

source /public/home/liuzhongpeng/miniconda3/etc/profile.d/conda.sh
conda activate /public/home/liuzhongpeng/miniconda3/envs/singularity

# 功能：根据靶基因的表达排名计算每个 regulon 在每个 metacell 中的活性。
# 输入：metacell loom 和完整 ctx TSV；这里使用全部 ctx regulon。
# 输出：03_metacells_regulon_AUC.csv，行是 metacell，列是 regulon。
SCENIC="/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce"
IMAGE="/public/home/liuzhongpeng/sif/aertslab-pyscenic-0.12.1.sif"
METACELL_LOOM="${SCENIC}/input_metacells/00-2.mc_mat_for_step1.loom"
REGULONS="${SCENIC}/results_metacells/02_ctx_regulons.tsv"
AUCELL="${SCENIC}/results_metacells/03_metacells_regulon_AUC.csv"

export HDF5_USE_FILE_LOCKING=FALSE
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

if [[ ! -s "${AUCELL}" ]]; then
  time singularity exec --bind /public:/public "${IMAGE}" \
    pyscenic aucell \
    "${METACELL_LOOM}" "${REGULONS}" \
    --num_workers "${SLURM_CPUS_PER_TASK}" \
    --seed 1 \
    --output "${AUCELL}"
fi

echo "metacell AUCell：${AUCELL}"
