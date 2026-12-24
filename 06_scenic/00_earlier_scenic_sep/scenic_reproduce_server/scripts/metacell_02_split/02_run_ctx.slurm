#!/usr/bin/env bash
#SBATCH --job-name=Rice_SCENIC_ctx
#SBATCH -p Low
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --cpus-per-task=64
#SBATCH --mem=490G
#SBATCH --time=7-00:00:00
#SBATCH -o /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/logs/metacell_02_split/ctx.%j.out
#SBATCH -e /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/logs/metacell_02_split/ctx.%j.err

set -euo pipefail

source /public/home/liuzhongpeng/miniconda3/etc/profile.d/conda.sh
conda activate /public/home/liuzhongpeng/miniconda3/envs/singularity

# 功能：用 motif 富集和 motif—TF 注释对候选调控关系进行标准剪枝。
# 输入：GRN 邻接表、rankings.feather、motif 注释表和 metacell loom。
# 输出：results_metacells/02_ctx_regulons.tsv。
SCENIC="/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce"
IMAGE="/public/home/liuzhongpeng/sif/aertslab-pyscenic-0.12.1.sif"
REFERENCE="${SCENIC}/reference/Combined_CISBP310_PlantTFDBv5_rice"

ADJACENCIES="${SCENIC}/results_metacells/01_GRNBoost2_adjacencies.tsv"
METACELL_LOOM="${SCENIC}/input_metacells/00-2.mc_mat_for_step1.loom"
RANKINGS="${REFERENCE}/cistarget_db/Rice_TSS3kb_CISBP310_PlantTFDBv5.genes_vs_motifs.rankings.feather"
ANNOTATIONS="${REFERENCE}/final/motif_annotations.tbl"
REGULONS="${SCENIC}/results_metacells/02_ctx_regulons.tsv"

export HDF5_USE_FILE_LOCKING=FALSE
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

if [[ ! -s "${REGULONS}" ]]; then
  if [[ ! -s "${ADJACENCIES}" ]]; then
    echo "错误：请先完成 01_run_GRN.slurm，GRN 邻接表尚不存在或为空。" >&2
    exit 1
  fi

  # 保留原 ctx 参数；标准剪枝，不添加 --no_pruning。
  # 此步使用 64 个进程；16 worker × 4 线程只用于 GRN。
  time singularity exec --bind /public:/public "${IMAGE}" \
    pyscenic ctx \
    "${ADJACENCIES}" "${RANKINGS}" \
    --annotations_fname "${ANNOTATIONS}" \
    --expression_mtx_fname "${METACELL_LOOM}" \
    --mode dask_multiprocessing \
    --num_workers "${SLURM_CPUS_PER_TASK}" \
    --output "${REGULONS}"
fi

if [[ ! -s "${REGULONS}" ]]; then
  echo "错误：ctx 没有生成非空结果。" >&2
  exit 1
fi

echo "ctx 结果：${REGULONS}"
