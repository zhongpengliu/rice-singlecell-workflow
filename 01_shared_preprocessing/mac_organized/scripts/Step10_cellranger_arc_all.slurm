#!/usr/bin/env bash
#SBATCH --job-name=Rice_ARC
#SBATCH -p Low
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --cpus-per-task=64
#SBATCH --mem=300G
#SBATCH --time=3-00:00:00
#SBATCH --array=1-22%1
#SBATCH -o /public/home/liuzhongpeng/rice_singlecell_atlas/logs/arc.%A_%a.out
#SBATCH -e /public/home/liuzhongpeng/rice_singlecell_atlas/logs/arc.%A_%a.err

set -euo pipefail
export LC_ALL=C
shopt -s nullglob

# ============================================================
# Step 10：批量运行 Cell Ranger ARC
#
# 22个Multiome样本：每个数组任务处理1个样本，同时最多运行1个。
# 每个任务申请64 CPU、300G内存；ARC使用64 CPU、280 GB内存预算。
# 保留已有输出目录，由ARC判断恢复状态，不仅凭summary.csv跳过。
# ============================================================

ROOT="${ROOT:-$HOME/rice_singlecell_atlas}"
LIB_DIR="$ROOT/metadata/cellranger_libraries"
REF="${REF:-$ROOT/reference/MSU7/MSU7}"
OUT_ROOT="$ROOT/results/cellranger_arc"
CORES="${SLURM_CPUS_PER_TASK:-64}"
ARC_MEM=280

[[ "$ROOT" == /* && "$REF" == /* ]] || {
    echo "[ERROR] ROOT和REF必须使用以/开头的完整路径"
    exit 1
}

# ------------------------------------------------------------
# 10.1：按CSV文件名排序，选择当前数组任务对应的样本
# ------------------------------------------------------------

[[ -d "$LIB_DIR" ]] || { echo "[ERROR] 文库目录不存在：$LIB_DIR"; exit 1; }
LIBRARIES=("$LIB_DIR"/*.csv)

if [[ "${#LIBRARIES[@]}" -ne 22 ]]; then
    echo "[ERROR] 应有22个样本CSV，当前为${#LIBRARIES[@]}个，请先完成Step9"
    exit 1
fi

TASK_ID="${SLURM_ARRAY_TASK_ID:-}"
if [[ ! "$TASK_ID" =~ ^[1-9][0-9]*$ ]]; then
    echo "[ERROR] 缺少有效的SLURM_ARRAY_TASK_ID，请通过sbatch提交数组任务"
    exit 1
fi
if (( TASK_ID > ${#LIBRARIES[@]} )); then
    echo "[ERROR] 数组任务编号越界：${TASK_ID}，允许1-${#LIBRARIES[@]}"
    exit 1
fi

LIB="${LIBRARIES[$((TASK_ID - 1))]}"
SAMPLE="${LIB##*/}"
SAMPLE="${SAMPLE%.csv}"

[[ -s "$LIB" && -f "$LIB" ]] || { echo "[ERROR] CSV不存在或为空：$LIB"; exit 1; }
if [[ ! "$SAMPLE" =~ ^[A-Za-z0-9_]+_Rep[12]$ || "${#SAMPLE}" -gt 64 ]]; then
    echo "[ERROR] 样本名不符合本项目约定或超过ARC的64字符限制：$SAMPLE"
    exit 1
fi

# ------------------------------------------------------------
# 10.2：检查工具、参考和资源，创建输出父目录
# ------------------------------------------------------------

command -v cellranger-arc >/dev/null 2>&1 || {
    echo "[ERROR] 找不到cellranger-arc，请在提交前使其在PATH中可用"
    exit 1
}
[[ -d "$REF" ]] || { echo "[ERROR] 参考目录不存在：$REF"; exit 1; }
[[ -s "$REF/fasta/genome.fa" ]] || { echo "[ERROR] 参考缺少fasta/genome.fa：$REF"; exit 1; }

if [[ ! "$CORES" =~ ^[1-9][0-9]*$ ]]; then
    echo "[ERROR] 无效的CPU数：$CORES"
    exit 1
fi
if [[ -n "${SLURM_MEM_PER_NODE:-}" ]]; then
    if [[ ! "$SLURM_MEM_PER_NODE" =~ ^[1-9][0-9]*$ ]]; then
        echo "[ERROR] 无效的SLURM_MEM_PER_NODE：$SLURM_MEM_PER_NODE"
        exit 1
    fi
    if (( ARC_MEM * 1024 >= SLURM_MEM_PER_NODE )); then
        echo "[ERROR] ARC的${ARC_MEM} GB预算没有低于Slurm内存配额，请核对--mem"
        exit 1
    fi
fi

ARC_VERSION=$(cellranger-arc --version)
echo "[CONFIG] task=$TASK_ID | sample=$SAMPLE | ARC=$ARC_VERSION"
echo "[CONFIG] CPU=$CORES | ARC内存预算=${ARC_MEM} GB | libraries=$LIB"
echo "[CONFIG] reference=$REF | output=$OUT_ROOT/$SAMPLE"

mkdir -p "$OUT_ROOT"
cd "$OUT_ROOT"
if [[ -d "$OUT_ROOT/$SAMPLE" ]]; then
    echo "[RESUME] 已有样本目录，交由ARC检查完成状态或恢复未完成步骤：$SAMPLE"
fi

# ------------------------------------------------------------
# 10.3：运行ARC，正常退出后检查下游需要的输出
# ------------------------------------------------------------

cellranger-arc count \
    --id="$SAMPLE" \
    --reference="$REF" \
    --libraries="$LIB" \
    --create-bam=true \
    --localcores="$CORES" \
    --localmem="$ARC_MEM"

REQUIRED_FILES=(
    "summary.csv"
    "web_summary.html"
    "filtered_feature_bc_matrix.h5"
    "raw_feature_bc_matrix.h5"
    "filtered_feature_bc_matrix/matrix.mtx.gz"
    "filtered_feature_bc_matrix/features.tsv.gz"
    "filtered_feature_bc_matrix/barcodes.tsv.gz"
    "atac_fragments.tsv.gz"
    "atac_fragments.tsv.gz.tbi"
    "atac_peaks.bed"
    "per_barcode_metrics.csv"
    "gex_possorted_bam.bam"
    "gex_possorted_bam.bam.bai"
    "atac_possorted_bam.bam"
    "atac_possorted_bam.bam.bai"
)

for FILE in "${REQUIRED_FILES[@]}"; do
    if [[ ! -s "$OUT_ROOT/$SAMPLE/outs/$FILE" ]]; then
        echo "[ERROR] ARC已退出，但必要输出缺失或为空：$OUT_ROOT/$SAMPLE/outs/$FILE"
        exit 1
    fi
done

echo "[OK] 完成：${SAMPLE}，ARC正常退出且必要输出检查通过"
