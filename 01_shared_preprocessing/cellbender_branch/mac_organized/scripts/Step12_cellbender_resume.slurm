#!/usr/bin/env bash
#SBATCH --job-name=cellbender_resume
#SBATCH --array=0-21%2
#SBATCH --cpus-per-task=10
#SBATCH --mem=50G
#SBATCH --time=7-00:00:00
#SBATCH --output=/public/home/liuzhongpeng/rice_singlecell_atlas/logs/cellbender_resume_%A_%a.out
#SBATCH --error=/public/home/liuzhongpeng/rice_singlecell_atlas/logs/cellbender_resume_%A_%a.err

# ============================================================
# Step 12：复用已保存的 CellBender 检查点，恢复 MCKP 输出
# 先运行 Step12_fix_cellbender_empty_chunks.py；不更换原运行环境。
# 每个任务处理一个样本，最多同时处理两个样本。
# ============================================================

set -euo pipefail

ROOT="/public/home/liuzhongpeng/rice_singlecell_atlas"
eval "$(micromamba shell hook --shell bash)"
micromamba activate cellbender-cpu
command -v cellbender >/dev/null
command -v ptrepack >/dev/null

mapfile -t SAMPLES < <(
    find "${ROOT}/results/cellranger_arc" -mindepth 1 -maxdepth 1 -type d -printf '%f\n' | sort
)
if [[ "${#SAMPLES[@]}" -ne 22 ]]; then
    echo "错误：应有 22 个 Cell Ranger ARC 样本目录。" >&2
    exit 1
fi

SAMPLE="${SAMPLES[${SLURM_ARRAY_TASK_ID}]}"
INPUT_H5="${ROOT}/results/cellranger_arc/${SAMPLE}/outs/raw_feature_bc_matrix.h5"
OUTS="${ROOT}/results/cellbender_qc/${SAMPLE}/outs"
OUTPUT_H5="${OUTS}/cellbender_output.h5"
FILTERED_H5="${OUTS}/cellbender_output_filtered.h5"
SEURAT_H5="${OUTS}/cellbender_output_filtered_seurat.h5"
CHECKPOINT="${OUTS}/ckpt.tar.gz"

cd "${OUTS}"
echo "恢复样本：${SAMPLE} | $(date)"

if [[ ! -s "${OUTPUT_H5}" || ! -s "${FILTERED_H5}" ]]; then

    # 修改源码会影响部分版本的兼容性检查。
    # 使用 force-use-checkpoint 前，核对检查点的原输入、epochs 和排除类型。
    # 仅允许恢复已经保存后验的样本，避免误从头计算。
    python - "${CHECKPOINT}" "${INPUT_H5}" <<'PY'
import inspect
import io
import os
import sys
import tarfile
from pathlib import Path
import numpy as np
from cellbender.remove_background import estimation

checkpoint, input_h5 = sys.argv[1:]
assert Path(input_h5).is_file(), "缺少原始输入文件"
source = inspect.getsource(estimation.MultipleChoiceKnapsack._gene_chunk_iterator)
assert "return [logic for logic in gene_logic_arrays if np.any(logic)]" in source, "尚未修复空分块"
with tarfile.open(checkpoint, "r:gz") as archive:
    files = [member for member in archive.getmembers() if member.isfile()]
    assert any(Path(member.name).name == "posterior.h5" for member in files), "检查点没有后验，停止恢复"
    args_files = [member for member in files if member.name.endswith("_args.npy")]
    assert len(args_files) == 1, "检查点参数文件数量异常"
    saved_args = np.load(io.BytesIO(archive.extractfile(args_files[0]).read()), allow_pickle=True).item()
assert os.path.realpath(saved_args.input_file) == os.path.realpath(input_h5), "检查点属于其他输入文件"
assert saved_args.epochs == 150, "原 epochs 不是 150，请先核对原运行参数"
assert saved_args.exclude_features == ["Peaks"], "原排除类型不是 Peaks，请先核对原运行参数"
print("检查点输入与样本匹配，包含已保存后验。")
PY

    # 保存原日志；数据矩阵仍输出到原来的样本/outs 目录。
    STAMP="$(date +%Y%m%d_%H%M%S)_${SLURM_JOB_ID}"
    if [[ -f "cellbender_output.log" ]]; then
        cp -p "cellbender_output.log" "cellbender_output.before_resume_${STAMP}.log"
    fi

    cellbender remove-background \
        --input "${INPUT_H5}" \
        --output "${OUTPUT_H5}" \
        --checkpoint "${CHECKPOINT}" \
        --force-use-checkpoint \
        --exclude-feature-types Peaks \
        --fpr 0.01 \
        --epochs 150 \
        --cpu-threads "${SLURM_CPUS_PER_TASK}" \
        --estimator mckp

    # 未启用 estimator-multiple-cpu：串行执行分块，便于控制资源和查看进度。
fi

if [[ ! -s "${OUTPUT_H5}" || ! -s "${FILTERED_H5}" ]]; then
    echo "错误：CellBender 未生成完整和过滤后的计数矩阵。" >&2
    exit 1
fi

if [[ ! -s "${SEURAT_H5}" ]]; then
    ptrepack --complevel 5 \
        "${FILTERED_H5}:/matrix" \
        "${SEURAT_H5}:/matrix"
fi

echo "完成：${SAMPLE} | $(date)"
ls -lh "${OUTPUT_H5}" "${FILTERED_H5}" "${SEURAT_H5}"
