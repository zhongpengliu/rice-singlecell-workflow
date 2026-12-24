#!/usr/bin/env bash
#SBATCH --job-name=Rice_SCENIC_MC
#SBATCH -p Low
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --cpus-per-task=16
#SBATCH --mem=490G
#SBATCH --time=7-00:00:00
#SBATCH -o /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/logs/metacell_pyscenic.%j.out
#SBATCH -e /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/logs/metacell_pyscenic.%j.err

set -euo pipefail

# 使用服务器已经安装的 Singularity 环境。
source /public/home/liuzhongpeng/miniconda3/etc/profile.d/conda.sh
conda activate /public/home/liuzhongpeng/miniconda3/envs/singularity

# ============================================================
# Step 23M.2：metacell 版本 pySCENIC
#
# GRNBoost2、ctx、AUCell 都使用 metacell counts
# ============================================================

SCENIC="/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce"
IMAGE="/public/home/liuzhongpeng/sif/aertslab-pyscenic-0.12.1.sif"

INPUT="/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/input_metacells"
REFERENCE="/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/reference/Combined_CISBP310_PlantTFDBv5_rice"
RESULTS="/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/results_metacells"
SCRIPTS="/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/scripts/metacell_steps"

METACELL_LOOM="${INPUT}/00-2.mc_mat_for_step1.loom"
TF_FILE="${INPUT}/Rice_motif_supported_TFs.txt"

RANKINGS="${REFERENCE}/cistarget_db/Rice_TSS3kb_CISBP310_PlantTFDBv5.genes_vs_motifs.rankings.feather"
ANNOTATIONS="${REFERENCE}/final/motif_annotations.tbl"

ADJACENCIES="${RESULTS}/01_GRNBoost2_adjacencies.tsv"
REGULONS="${RESULTS}/02_ctx_regulons.tsv"
REGULON_PREFIX="${RESULTS}/02_ctx"
GMT="${REGULON_PREFIX}.regulons.gmt"
AUCELL="${RESULTS}/03_metacells_regulon_AUC.csv"

mkdir -p "${SCENIC}/results_metacells"
mkdir -p "${SCENIC}/logs"

export HDF5_USE_FILE_LOCKING=FALSE
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

# 1. 从 metacell 表达关系推断候选 TF—target 关系。
if [[ ! -s "${SCENIC}/results_metacells/01_GRNBoost2_adjacencies.tsv" ]]; then
  time singularity exec --bind /public:/public "${IMAGE}" \
    pyscenic grn \
    "${METACELL_LOOM}" "${TF_FILE}" \
    --method grnboost2 \
    --seed 1 \
    --num_workers "${SLURM_CPUS_PER_TASK}" \
    --output "${ADJACENCIES}"
fi

# GRN结果为空时立即停止，不能继续运行ctx。
if [[ ! -s "${SCENIC}/results_metacells/01_GRNBoost2_adjacencies.tsv" ]]; then
  echo "错误：GRNBoost2没有生成有效的邻接表。" >&2
  exit 1
fi

# 2. 使用水稻 motif 排名库和注释表筛选 regulon。
# 本版本采用 pySCENIC 标准剪枝，因此没有添加 --no_pruning。
if [[ ! -s "${SCENIC}/results_metacells/02_ctx_regulons.tsv" ]]; then
  time singularity exec --bind /public:/public "${IMAGE}" \
    pyscenic ctx \
    "${ADJACENCIES}" "${RANKINGS}" \
    --annotations_fname "${ANNOTATIONS}" \
    --expression_mtx_fname "${METACELL_LOOM}" \
    --mode dask_multiprocessing \
    --num_workers "${SLURM_CPUS_PER_TASK}" \
    --output "${REGULONS}"
fi

# 3. 将 ctx 结果转换为 GMT 和 TXT，保留至少含 10 个靶基因的 regulon。
if [[ ! -s "${SCENIC}/results_metacells/02_ctx.regulons.gmt" ]]; then
  singularity exec --bind /public:/public "${IMAGE}" \
    python "${SCRIPTS}/regulon2gmt.py"
fi

# 4. 计算每个 regulon 在每个 metacell 中的活性。
if [[ ! -s "${SCENIC}/results_metacells/03_metacells_regulon_AUC.csv" ]]; then
  time singularity exec --bind /public:/public "${IMAGE}" \
    pyscenic aucell \
    "${METACELL_LOOM}" "${REGULONS}" \
    --num_workers "${SLURM_CPUS_PER_TASK}" \
    --seed 1 \
    --output "${AUCELL}"
fi

echo "GRN：${ADJACENCIES}"
echo "Regulon：${REGULONS}"
echo "Regulon GMT：${GMT}"
echo "metacell AUCell：${AUCELL}"
