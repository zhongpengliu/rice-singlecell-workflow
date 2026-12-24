#!/usr/bin/env bash
#SBATCH --job-name=Rice_combined_cisTarget
#SBATCH -p Low
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --cpus-per-task=64
#SBATCH --mem=120G
#SBATCH --time=7-00:00:00
#SBATCH -o /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/logs/combined_cistarget.%j.out
#SBATCH -e /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/logs/combined_cistarget.%j.err

set -euo pipefail

# ============================================================
# 功能
# ============================================================
# 使用 CIS-BP 3.10 + PlantTFDB v5 合并后的 motif 扫描水稻 TSS ±3 kb，
# 生成与 combined motif ID 完全匹配的 cisTarget rankings 数据库。
#
# 输入：
#   1. Rice_gene_tss_updown3k.fasta
#   2. final/motifs_cb_format/       1,403 个合并 motif
#   3. final/motifs_list.txt         motif ID 列表
#
# 输出：
#   *.motifs_vs_genes.scores.feather    motif × gene 原始得分
#   *.genes_vs_motifs.scores.feather    上述得分矩阵的转置
#   *.genes_vs_motifs.rankings.feather  pySCENIC ctx 使用的排名库
#
# 后续 pySCENIC ctx 同时使用：
#   上述 rankings.feather + final/motif_annotations.tbl
# ============================================================

SCENIC="/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce"
REFERENCE="${SCENIC}/reference"
COMBINED="${REFERENCE}/Combined_CISBP310_PlantTFDBv5_rice/final"

FASTA="${REFERENCE}/Rice_gene_tss_updown3k.fasta"
MOTIF_DIR="${COMBINED}/motifs_cb_format"
MOTIF_LIST="${COMBINED}/motifs_list.txt"
ANNOTATIONS="${COMBINED}/motif_annotations.tbl"
VALIDATE_SCRIPT="${SCENIC}/scripts/combined_reference_steps/04_validate_CISBP_PlantTFDB_combined_reference.py"

CREATE_DB_DIR="${SCENIC}/tools/create_cisTarget_databases"
CREATE_DB="${CREATE_DB_DIR}/create_cistarget_motif_databases.py"

DB_DIR="${REFERENCE}/Combined_CISBP310_PlantTFDBv5_rice/cistarget_db"
DB_PREFIX="${DB_DIR}/Rice_TSS3kb_CISBP310_PlantTFDBv5"
RANKINGS="${DB_PREFIX}.genes_vs_motifs.rankings.feather"


# ============================================================
# 1. 检查环境和输入
# ============================================================

eval "$(micromamba shell hook --shell bash)"
micromamba activate create_cistarget_databases

mkdir -p "${DB_DIR}"

[[ -s "${FASTA}" ]]       || { echo "缺少 FASTA：${FASTA}" >&2; exit 1; }
[[ -d "${MOTIF_DIR}" ]]   || { echo "缺少 motif 目录：${MOTIF_DIR}" >&2; exit 1; }
[[ -s "${MOTIF_LIST}" ]]  || { echo "缺少 motif 列表：${MOTIF_LIST}" >&2; exit 1; }
[[ -s "${ANNOTATIONS}" ]] || { echo "缺少注释表：${ANNOTATIONS}" >&2; exit 1; }
[[ -s "${CREATE_DB}" ]]   || { echo "缺少建库程序：${CREATE_DB}" >&2; exit 1; }
[[ -s "${VALIDATE_SCRIPT}" ]] || { echo "缺少 Step 04 验证脚本：${VALIDATE_SCRIPT}" >&2; exit 1; }

# 现场重新验证输入，避免使用已经过期的 validation_report.txt。
python "${VALIDATE_SCRIPT}"

command -v cbust >/dev/null || { echo "当前环境找不到 cbust" >&2; exit 1; }
python -c 'import numpy, pandas, pyarrow, numba, flatbuffers'

N_GENES=$(grep -c '^>' "${FASTA}")
N_MOTIFS=$(grep -cve '^[[:space:]]*$' "${MOTIF_LIST}")
N_CB=$(find "${MOTIF_DIR}" -maxdepth 1 -type f -name '*.cb' | wc -l)

[[ "${N_MOTIFS}" -eq "${N_CB}" ]] || {
    echo "motifs_list 有 ${N_MOTIFS} 个 ID，但 .cb 有 ${N_CB} 个" >&2
    exit 1
}

echo "输入基因数：${N_GENES}"
echo "输入 motif 数：${N_MOTIFS}"
echo "使用线程数：${SLURM_CPUS_PER_TASK}"


# ============================================================
# 2. 防止覆盖已有数据库
# ============================================================

if compgen -G "${DB_PREFIX}*.feather" >/dev/null; then
    echo "发现已有 ${DB_PREFIX}*.feather；本次不覆盖。" >&2
    exit 1
fi


# ============================================================
# 3. 扫描 TSS ±3 kb 并生成 scores 和 rankings
# ============================================================
# FASTA 标题已经是 MSU7 gene ID；-g '^' 保持 gene ID 不变，并输出
# genes_vs_motifs 类型数据库。

python "${CREATE_DB}" \
    -f "${FASTA}" \
    -M "${MOTIF_DIR}" \
    -m "${MOTIF_LIST}" \
    -o "${DB_PREFIX}" \
    -g '^' \
    -t "${SLURM_CPUS_PER_TASK}" \
    -s 42


# ============================================================
# 4. 验证最终 rankings 中的基因和 motif
# ============================================================

[[ -s "${RANKINGS}" ]] || {
    echo "建库结束，但没有生成非空 rankings：${RANKINGS}" >&2
    exit 1
}

python - "${RANKINGS}" "${FASTA}" "${MOTIF_LIST}" "${CREATE_DB_DIR}" <<'PY'
import sys
from pathlib import Path

rankings = Path(sys.argv[1])
fasta = Path(sys.argv[2])
motif_list = Path(sys.argv[3])
sys.path.insert(0, sys.argv[4])

from cistarget_db import CisTargetDatabase

db_type, genes, motifs = (
    CisTargetDatabase.get_all_region_or_gene_ids_and_motif_or_track_ids_from_db(
        str(rankings)
    )
)

fasta_genes = {
    line[1:].split()[0]
    for line in fasta.read_text(encoding="utf-8").splitlines()
    if line.startswith(">")
}
expected_motifs = {
    line.strip()
    for line in motif_list.read_text(encoding="utf-8").splitlines()
    if line.strip()
}

if set(genes.ids) != fasta_genes:
    raise RuntimeError("rankings 中的 gene ID 与 FASTA 不一致")
if set(motifs.ids) != expected_motifs:
    raise RuntimeError("rankings 中的 motif ID 与 motifs_list 不一致")

print("rankings 验证通过")
print("数据库类型：", db_type)
print("基因数：", len(genes))
print("motif 数：", len(motifs))
print("结果文件：", rankings)
PY

echo "完成：${RANKINGS}"
