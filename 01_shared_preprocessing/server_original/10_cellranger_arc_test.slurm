#!/usr/bin/env bash
#SBATCH --job-name=ARC_Culm_R1
#SBATCH -p Low
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --cpus-per-task=64
#SBATCH --mem=300G
#SBATCH --time=3-00:00:00
#SBATCH -o /public/home/liuzhongpeng/rice_singlecell_atlas/logs/arc_Culm_Rep1.%j.out
#SBATCH -e /public/home/liuzhongpeng/rice_singlecell_atlas/logs/arc_Culm_Rep1.%j.err

set -euo pipefail

# ============================================================
# Step 10：Cell Ranger ARC count
# 测试样本：Culm_Rep1
#
# 软件：
#   Cell Ranger ARC 2.2.0
#
# 输入：
#   1. MSU7 reference
#   2. Culm_Rep1 libraries.csv
#
# 输出：
#   results/cellranger_arc/Culm_Rep1/
# ============================================================


# ------------------------------------------------------------
# 10.1 基本参数
# ------------------------------------------------------------

ROOT="$HOME/rice_singlecell_atlas"

SAMPLE="Culm_Rep1"

REF="$ROOT/reference/MSU7/MSU7"

LIB="$ROOT/metadata/cellranger_libraries/${SAMPLE}.csv"

OUT_ROOT="$ROOT/results/cellranger_arc"


# ------------------------------------------------------------
# 10.2 检查 Cell Ranger ARC
# ------------------------------------------------------------

if ! command -v cellranger-arc >/dev/null 2>&1; then
    echo "[ERROR] 找不到 cellranger-arc"
    exit 1
fi

echo "Cell Ranger ARC:"
cellranger-arc --version


# ------------------------------------------------------------
# 10.3 检查 reference
# ------------------------------------------------------------

if [[ ! -d "$REF" ]]; then
    echo "[ERROR] reference 不存在：$REF"
    exit 1
fi


# ------------------------------------------------------------
# 10.4 检查 libraries.csv
# ------------------------------------------------------------

if [[ ! -s "$LIB" ]]; then
    echo "[ERROR] libraries.csv 不存在：$LIB"
    exit 1
fi


# ------------------------------------------------------------
# 10.5 打印运行信息
# ------------------------------------------------------------

echo
echo "========================================"
echo "Step 10：Cell Ranger ARC count"
echo "========================================"
echo "Sample     : $SAMPLE"
echo "Reference  : $REF"
echo "Libraries  : $LIB"
echo "Output     : $OUT_ROOT/$SAMPLE"
echo "CPU        : ${SLURM_CPUS_PER_TASK:-64}"
echo "Memory     : 280 GB"
echo "Create BAM : true"
echo "========================================"
echo

echo "libraries.csv:"
cat "$LIB"
echo


# ------------------------------------------------------------
# 10.6 创建输出目录
# ------------------------------------------------------------

mkdir -p "$OUT_ROOT"

cd "$OUT_ROOT"


# ------------------------------------------------------------
# 10.7 防止已有结果目录冲突
# ------------------------------------------------------------

if [[ -d "$SAMPLE" ]]; then
    echo "[ERROR] 输出目录已经存在："
    echo "$OUT_ROOT/$SAMPLE"
    echo
    echo "请先检查该目录是否为之前失败任务留下的残留。"
    exit 1
fi


# ------------------------------------------------------------
# 10.8 运行 Cell Ranger ARC
# ------------------------------------------------------------

cellranger-arc count \
    --id="$SAMPLE" \
    --reference="$REF" \
    --libraries="$LIB" \
    --create-bam=true \
    --localcores=64 \
    --localmem=280


# ------------------------------------------------------------
# 10.9 最终检查
# ------------------------------------------------------------

OUT="$OUT_ROOT/$SAMPLE/outs"

if [[ ! -d "$OUT" ]]; then
    echo "[ERROR] 未找到 outs 目录：$OUT"
    exit 1
fi

echo
echo "========================================"
echo "[OK] Cell Ranger ARC 完成"
echo "========================================"
echo "Sample : $SAMPLE"
echo "结果   : $OUT"
echo "========================================"
