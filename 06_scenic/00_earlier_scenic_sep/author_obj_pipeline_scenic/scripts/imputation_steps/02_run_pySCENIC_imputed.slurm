#!/usr/bin/env bash
#SBATCH --job-name=Rice_SCENIC_NMF
#SBATCH -p Low
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --cpus-per-task=10
#SBATCH --mem=180G
#SBATCH --time=7-00:00:00
#SBATCH -o /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/logs/pyscenic_nmf.%j.out
#SBATCH -e /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/logs/pyscenic_nmf.%j.err

set -euo pipefail

# ============================================================
# Step 23I.2：NMF填补版pySCENIC
#
# GRN、ctx：使用NMF填补后的Sketch细胞
# AUCell：使用未填补的全部原始单细胞
# ============================================================

SCENIC="/public/home/liuzhongpeng/rice_singlecell_atlas/scenic"
IMAGE="/public/home/liuzhongpeng/sif/aertslab-pyscenic-0.12.1.sif"

INPUT="/scenic/input_imputed_k50"
REFERENCE="/scenic/reference/Combined_CISBP310_PlantTFDBv5_rice"
OUTPUT="/scenic/results_imputed_k50"

NMF_LOOM="${INPUT}/sketch_NMF_k50_for_GRN.loom"
ALL_CELL_LOOM="/scenic/input/rice_SCENIC_expression.loom"
TF_FILE="${INPUT}/expressed_candidate_TFs.txt"

RANKINGS="${REFERENCE}/cistarget_db/Rice_TSS3kb_CISBP310_PlantTFDBv5.genes_vs_motifs.rankings.feather"
ANNOTATIONS="${REFERENCE}/final/motif_annotations.tbl"

ADJACENCIES="${OUTPUT}/01_GRN_adjacencies.tsv"
REGULONS="${OUTPUT}/02_regulons.tsv"
AUCELL="${OUTPUT}/03_AUCell_all_original_cells.csv"

mkdir -p "${SCENIC}/results_imputed_k50"

export HDF5_USE_FILE_LOCKING=FALSE
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

# 1. 根据表达量推断TF—候选靶基因
time singularity exec --bind "${SCENIC}:/scenic" "${IMAGE}" \
  pyscenic grn \
  "${NMF_LOOM}" "${TF_FILE}" \
  --method grnboost2 \
  --seed 777 \
  --num_workers "${SLURM_CPUS_PER_TASK}" \
  --output "${ADJACENCIES}"

# 2. 使用motif富集和标准剪枝获得regulon
time singularity exec --bind "${SCENIC}:/scenic" "${IMAGE}" \
  pyscenic ctx \
  "${ADJACENCIES}" "${RANKINGS}" \
  --annotations_fname "${ANNOTATIONS}" \
  --expression_mtx_fname "${NMF_LOOM}" \
  --mode dask_multiprocessing \
  --num_workers "${SLURM_CPUS_PER_TASK}" \
  --output "${REGULONS}"

# 3. 在全部原始单细胞中计算regulon活性
time singularity exec --bind "${SCENIC}:/scenic" "${IMAGE}" \
  pyscenic aucell \
  "${ALL_CELL_LOOM}" "${REGULONS}" \
  --num_workers "${SLURM_CPUS_PER_TASK}" \
  --seed 777 \
  --output "${AUCELL}"

echo "完成：${SCENIC}/results_imputed_k50"

