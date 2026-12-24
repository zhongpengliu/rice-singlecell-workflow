#!/usr/bin/env bash
#SBATCH --job-name=Rice_ARC
#SBATCH -p Low
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --cpus-per-task=64
#SBATCH --mem=300G
#SBATCH --time=3-00:00:00
#SBATCH -o /public/home/liuzhongpeng/rice_singlecell_atlas/logs/arc.%A_%a.out
#SBATCH -e /public/home/liuzhongpeng/rice_singlecell_atlas/logs/arc.%A_%a.err

set -euo pipefail

# ============================================================
# Step 11：批量运行 Cell Ranger ARC
# 每个任务处理 1 个 Multiome 样本
# ============================================================

ROOT="$HOME/rice_singlecell_atlas"
LIB_DIR="$ROOT/metadata/cellranger_libraries"
REF="$ROOT/reference/MSU7/MSU7"
OUT_ROOT="$ROOT/results/cellranger_arc"

# ------------------------------------------------------------
# 1. 获取样本
# ------------------------------------------------------------

mapfile -t SAMPLES < <(
    find "$LIB_DIR" -maxdepth 1 -name '*.csv' -printf '%f\n' \
    | sed 's/\.csv$//' \
    | sort
)

SAMPLE="${SAMPLES[$((SLURM_ARRAY_TASK_ID - 1))]}"
LIB="$LIB_DIR/${SAMPLE}.csv"

echo "========================================"
echo "Sample : $SAMPLE"
echo "ARC    : $(cellranger-arc --version)"
echo "========================================"

# ------------------------------------------------------------
# 2. 已完成样本自动跳过
# ------------------------------------------------------------

if [[ -s "$OUT_ROOT/$SAMPLE/outs/summary.csv" ]]; then
    echo "[SKIP] 已完成：$SAMPLE"
    exit 0
fi

# ------------------------------------------------------------
# 3. Cell Ranger ARC
# ------------------------------------------------------------

cd "$OUT_ROOT"

cellranger-arc count \
    --id="$SAMPLE" \
    --reference="$REF" \
    --libraries="$LIB" \
    --create-bam=true \
    --localcores=64 \
    --localmem=280

echo "[OK] 完成：$SAMPLE"
