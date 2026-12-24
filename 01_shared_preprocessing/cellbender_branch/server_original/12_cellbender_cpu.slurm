#!/usr/bin/env bash
#SBATCH --job-name=cellbender
#SBATCH --array=0-21%11
#SBATCH --cpus-per-task=10
#SBATCH --mem=50G
#SBATCH --time=7-00:00:00
#SBATCH --output=/public/home/liuzhongpeng/rice_singlecell_atlas/logs/cellbender_%A_%a.out
#SBATCH --error=/public/home/liuzhongpeng/rice_singlecell_atlas/logs/cellbender_%A_%a.err
set -euo pipefail
ROOT="/public/home/liuzhongpeng/rice_singlecell_atlas"
INPUT_DIR="${ROOT}/results/cellranger_arc"
OUTPUT_DIR="${ROOT}/results/cellbender_qc"
# 每个样本使用 32 个 CPU 线程。
# 并行样本数由脚本顶部的 #SBATCH --array=0-21%2 控制。
CPU_THREADS=10
if [[ "${CPU_THREADS}" -gt "${SLURM_CPUS_PER_TASK}" ]]; then
  echo "错误：CPU_THREADS 不能超过 --cpus-per-task。" >&2
  exit 1
fi
eval "$(micromamba shell hook --shell bash)"
micromamba activate cellbender-cpu
command -v cellbender >/dev/null
command -v ptrepack >/dev/null
# 按目录名排序，数组编号 0-21 分别对应 22 个样本。
mapfile -t SAMPLES < <(
  find "${INPUT_DIR}" -mindepth 1 -maxdepth 1 -type d -printf '%f\n' | sort
)
if [[ "${#SAMPLES[@]}" -ne 22 ]]; then
  echo "错误：${INPUT_DIR} 下应有 22 个样本，实际找到 ${#SAMPLES[@]} 个。" >&2
  exit 1
fi
SAMPLE="${SAMPLES[${SLURM_ARRAY_TASK_ID}]}"
INPUT_H5="${INPUT_DIR}/${SAMPLE}/outs/raw_feature_bc_matrix.h5"
OUTS="${OUTPUT_DIR}/${SAMPLE}/outs"
OUTPUT_H5="${OUTS}/cellbender_output.h5"
FILTERED_H5="${OUTS}/cellbender_output_filtered.h5"
SEURAT_H5="${OUTS}/cellbender_output_filtered_seurat.h5"
if [[ ! -s "${INPUT_H5}" ]]; then
  echo "错误：缺少输入文件 ${INPUT_H5}" >&2
  exit 1
fi
mkdir -p "${OUTS}"
echo "样本：${SAMPLE}"
echo "输入：${INPUT_H5}"
echo "每个样本 CPU 线程数：${CPU_THREADS}"
echo "开始：$(date)"
# 每个样本进入自己的 outs 目录，防止并行任务共用 CellBender checkpoint。
cd "${OUTS}"
if [[ ! -s "${FILTERED_H5}" ]]; then
  cellbender remove-background \
    --input "${INPUT_H5}" \
    --output "${OUTPUT_H5}" \
    --exclude-feature-types Peaks \
    --fpr 0.01 \
    --epochs 150 \
    --cpu-threads "${CPU_THREADS}" \
    --estimator-multiple-cpu
else
  echo "已存在 ${FILTERED_H5}，跳过 CellBender 计算。"
fi
# 提取 /matrix，使输出兼容 Seurat::Read10X_h5()。
if [[ ! -s "${SEURAT_H5}" ]]; then
  ptrepack \
    --complevel 5 \
    "${FILTERED_H5}:/matrix" \
    "${SEURAT_H5}:/matrix"
else
  echo "已存在 ${SEURAT_H5}，跳过 ptrepack。"
fi
echo "完成：${SAMPLE} | $(date)"
ls -lh "${OUTPUT_H5}" "${FILTERED_H5}" "${SEURAT_H5}"
