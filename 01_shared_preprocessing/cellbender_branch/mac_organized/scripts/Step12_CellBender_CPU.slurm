#!/usr/bin/env bash
#SBATCH --job-name=Rice_CellBender
#SBATCH --array=0-21%11
#SBATCH --cpus-per-task=10
#SBATCH --mem=50G
#SBATCH --time=7-00:00:00
#SBATCH --output=/public/home/liuzhongpeng/rice_singlecell_atlas/logs/cellbender_%A_%a.out
#SBATCH --error=/public/home/liuzhongpeng/rice_singlecell_atlas/logs/cellbender_%A_%a.err

# ============================================================
# Step 12：CellBender CPU 去除环境 RNA，生成 Seurat 输入
# 每个任务处理一个样本；沿用原来的10线程、50G和最多11任务并行。
# 已有过滤矩阵时跳过训练；已有检查点但矩阵未完成时提示使用恢复脚本。
# ============================================================

set -euo pipefail

# Step 12.1：路径和运行参数
ROOT="/public/home/liuzhongpeng/rice_singlecell_atlas"
INPUT_DIR="${ROOT}/results/cellranger_arc"
OUTPUT_DIR="${ROOT}/results/cellbender_qc"
CPU_THREADS="${SLURM_CPUS_PER_TASK}"

eval "$(micromamba shell hook --shell bash)"
micromamba activate cellbender-cpu
command -v cellbender >/dev/null
command -v ptrepack >/dev/null

# Step 12.2：确定数组任务对应的样本
mapfile -t SAMPLES < <(
    find "${INPUT_DIR}" -mindepth 1 -maxdepth 1 -type d -printf '%f\n' | sort
)
if [[ "${#SAMPLES[@]}" -ne 22 ]]; then
    echo "错误：Cell Ranger ARC 输入目录应有22个样本。" >&2
    exit 1
fi
TASK_ID="${SLURM_ARRAY_TASK_ID:?请使用 sbatch 提交数组任务}"
if (( TASK_ID < 0 || TASK_ID >= ${#SAMPLES[@]} )); then
    echo "错误：数组编号不在0到21之间。" >&2
    exit 1
fi

SAMPLE="${SAMPLES[${TASK_ID}]}"
INPUT_H5="${INPUT_DIR}/${SAMPLE}/outs/raw_feature_bc_matrix.h5"
OUTS="${OUTPUT_DIR}/${SAMPLE}/outs"
OUTPUT_H5="${OUTS}/cellbender_output.h5"
FILTERED_H5="${OUTS}/cellbender_output_filtered.h5"
SEURAT_H5="${OUTS}/cellbender_output_filtered_seurat.h5"

if [[ ! -s "${INPUT_H5}" ]]; then
    echo "错误：缺少输入 ${INPUT_H5}" >&2
    exit 1
fi
mkdir -p "${OUTS}"
cd "${OUTS}"
echo "样本：${SAMPLE} | 开始：$(date)"

# Step 12.3：输入必须是 raw 矩阵，包括空液滴
# Peaks 排除于背景模型，但仍可能保留在输出；Step13只提取Gene Expression。
if [[ -s "${FILTERED_H5}" ]]; then
    echo "[SKIP] 已有过滤后的去背景计数矩阵，不再训练。"
elif [[ -s "${OUTS}/ckpt.tar.gz" ]]; then
    echo "错误：已有检查点，但过滤矩阵未完成。" >&2
    echo "请使用已核对检查点匹配关系的 Step12_cellbender_resume.slurm 恢复输出。" >&2
    exit 1
else
    cellbender remove-background \
        --input "${INPUT_H5}" \
        --output "${OUTPUT_H5}" \
        --exclude-feature-types Peaks \
        --fpr 0.01 \
        --epochs 150 \
        --cpu-threads "${CPU_THREADS}" \
        --estimator mckp \
        --estimator-multiple-cpu
fi

if [[ ! -s "${FILTERED_H5}" ]]; then
    echo "错误：没有生成过滤后的计数矩阵。" >&2
    exit 1
fi

# Step 12.4：只提取/matrix，生成兼容Read10X_h5的文件
# 先写临时文件，转换成功后才使用最终文件名。
if [[ ! -s "${SEURAT_H5}" ]]; then
    TEMP_H5="${OUTS}/cellbender_seurat_${SLURM_JOB_ID}_${TASK_ID}.tmp.h5"
    ptrepack --complevel 5 "${FILTERED_H5}:/matrix" "${TEMP_H5}:/matrix"
    mv "${TEMP_H5}" "${SEURAT_H5}"
else
    echo "[SKIP] 已有Seurat兼容矩阵。"
fi

# Step 12.5：检查矩阵基本结构，避免只凭文件非空判断完成
python - "${SEURAT_H5}" <<'PY'
import sys
import tables

with tables.open_file(sys.argv[1], "r") as f:
    matrix = f.root.matrix
    n_features, n_barcodes = map(int, matrix.shape.read())
    assert n_features > 0 and n_barcodes > 0, "矩阵维度为空"
    assert matrix.barcodes.shape[0] == n_barcodes, "条形码数量与矩阵不一致"
    assert matrix.features.name.shape[0] == n_features, "特征数量与矩阵不一致"
    assert matrix.indptr.shape[0] == n_barcodes + 1, "稀疏矩阵列指针异常"
    assert matrix.data.shape[0] == matrix.indices.shape[0] > 0, "计数数组异常或为空"
print("[OK] H5矩阵结构检查通过；RNA/Peaks类型在Step13读取时区分。")
PY

echo "完成：${SAMPLE} | $(date)"
ls -lh "${FILTERED_H5}" "${SEURAT_H5}"
