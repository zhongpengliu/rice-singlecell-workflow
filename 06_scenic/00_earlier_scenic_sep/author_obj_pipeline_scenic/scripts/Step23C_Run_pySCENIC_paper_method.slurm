#!/usr/bin/env bash
#SBATCH --job-name=Rice_pySCENIC
#SBATCH -p Low
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --cpus-per-task=8
#SBATCH --mem=300G
#SBATCH --time=7-00:00:00
#SBATCH -o /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/logs/pyscenic.%j.out
#SBATCH -e /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/logs/pyscenic.%j.err

set -euo pipefail

# ============================================================
# Step 23C：按照论文Methods运行pySCENIC 0.12.1
#
# 论文参数：LogNormalize(scale.factor=10000)、GRNBoost2、
# n_jobs=8、seed=42；ctx采用默认剪枝设置。
# 每一步输出非空后才进入下一步，并支持断点续跑。
# ============================================================

ROOT="/public/home/liuzhongpeng/rice_singlecell_atlas"
INPUT_DIR="${ROOT}/scenic/input"
REFERENCE_DIR="${ROOT}/scenic/reference"
OUT_DIR="${ROOT}/scenic/results"

EXPRESSION_LOOM="${INPUT_DIR}/rice_SCENIC_expression.loom"
TF_FILE="${REFERENCE_DIR}/Rice_plantTFDB_TF_list.txt"
MOTIF_FILE="${REFERENCE_DIR}/rice_plantTFDB_motif.tbl"
ADJACENCIES="${OUT_DIR}/rice_SCENIC.adjacencies.tsv"
REGULONS="${OUT_DIR}/rice_SCENIC.regulons.csv"
AUC_LOOM="${OUT_DIR}/rice_SCENIC.aucell.loom"

WORKERS="${SLURM_CPUS_PER_TASK}"
SEED=42

mkdir -p "${OUT_DIR}"

# 激活固定版本环境。若环境名称不同，只修改下一行。
eval "$(micromamba shell hook --shell bash)"
micromamba activate pyscenic-0.12.1

command -v pyscenic >/dev/null
[[ -s "${EXPRESSION_LOOM}" ]] || { echo "缺少loom：${EXPRESSION_LOOM}" >&2; exit 1; }
[[ -s "${TF_FILE}" ]] || { echo "缺少TF名单：${TF_FILE}" >&2; exit 1; }
[[ -s "${MOTIF_FILE}" ]] || { echo "缺少motif注释：${MOTIF_FILE}" >&2; exit 1; }
[[ -s "${INPUT_DIR}/Step23B_input_check.json" ]] || {
  echo "缺少Step23B检查结果，不能提交昂贵计算。" >&2
  exit 1
}

mapfile -t RANKING_DATABASES < <(
  find "${REFERENCE_DIR}" -maxdepth 1 -type f \
    -name 'Rice_gene_tss*.genes_vs_motifs.rankings.feather' | sort
)
if [[ "${#RANKING_DATABASES[@]}" -eq 0 ]]; then
  echo "未找到水稻cisTarget rankings.feather。" >&2
  exit 1
fi

# 防止每个worker内部再次开启大量BLAS线程。
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

python -c 'import pyscenic, sys; print("Python", sys.version); print("pySCENIC", pyscenic.__version__)' \
  > "${OUT_DIR}/software_versions.txt"

echo "Step 23C.1：GRNBoost2"
if [[ ! -s "${ADJACENCIES}" ]]; then
  pyscenic grn \
    --num_workers "${WORKERS}" \
    --method grnboost2 \
    --seed "${SEED}" \
    --sparse \
    --output "${ADJACENCIES}" \
    "${EXPRESSION_LOOM}" \
    "${TF_FILE}"
else
  echo "已存在非空邻接表，跳过GRNBoost2。"
fi
[[ -s "${ADJACENCIES}" ]] || { echo "GRNBoost2没有生成有效结果。" >&2; exit 1; }

echo "Step 23C.2：cisTarget motif富集与regulon剪枝"
if [[ ! -s "${REGULONS}" ]]; then
  pyscenic ctx \
    "${ADJACENCIES}" \
    "${RANKING_DATABASES[@]}" \
    --annotations_fname "${MOTIF_FILE}" \
    --expression_mtx_fname "${EXPRESSION_LOOM}" \
    --mode custom_multiprocessing \
    --output "${REGULONS}" \
    --num_workers "${WORKERS}"
else
  echo "已存在非空regulon文件，跳过ctx。"
fi
[[ -s "${REGULONS}" ]] || { echo "ctx没有生成有效regulon结果。" >&2; exit 1; }

echo "Step 23C.3：AUCell"
if [[ ! -s "${AUC_LOOM}" ]]; then
  pyscenic aucell \
    "${EXPRESSION_LOOM}" \
    "${REGULONS}" \
    --output "${AUC_LOOM}" \
    --num_workers "${WORKERS}" \
    --seed "${SEED}"
else
  echo "已存在非空AUCell loom，跳过AUCell。"
fi
[[ -s "${AUC_LOOM}" ]] || { echo "AUCell没有生成有效结果。" >&2; exit 1; }

echo "Step23C完成：${AUC_LOOM}"
