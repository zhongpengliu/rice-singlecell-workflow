#!/usr/bin/env bash
#SBATCH --job-name=Rice_cisTarget
#SBATCH -p Low
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --cpus-per-task=30
#SBATCH --mem=120G
#SBATCH --time=7-00:00:00
#SBATCH -o /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/logs/cistarget.%j.out
#SBATCH -e /public/home/liuzhongpeng/rice_singlecell_atlas/scenic/logs/cistarget.%j.err

set -euo pipefail

# Step 23.1：扫描每个基因 TSS ±3 kb 序列中的 269 个 motif，建立 cisTarget 数据库。
ROOT="/public/home/liuzhongpeng/rice_singlecell_atlas/scenic"
REF="${ROOT}/reference"
CREATE_DB="${ROOT}/tools/create_cisTarget_databases/create_cistarget_motif_databases.py"
DB_PREFIX="${REF}/Rice_gene_tss_updown3k"
RANKINGS="${DB_PREFIX}.genes_vs_motifs.rankings.feather"

# 建库程序、Cluster-Buster 和 Python 依赖应先安装在同一环境。
eval "$(micromamba shell hook --shell bash)"
micromamba activate create_cistarget_databases

[[ -f "${CREATE_DB}" ]] || { echo "缺少建库程序：${CREATE_DB}" >&2; exit 1; }
command -v cbust >/dev/null || { echo "当前环境找不到 cbust" >&2; exit 1; }
python -c 'import numpy, pandas, pyarrow, numba, flatbuffers'

# 检查 FASTA、.cb、motif 列表及注释 ID 的一致性。
python "${ROOT}/scripts/Step23_0_Check_reference.py" --reference-dir "${REF}"

# 避免重跑时覆盖已经生成的数据库或上次失败留下的部分文件。
if compgen -G "${DB_PREFIX}*.feather" > /dev/null; then
  echo "发现已有 ${DB_PREFIX}*.feather；请先检查现有结果。" >&2
  exit 1
fi

# FASTA 标题已是基因 ID；-g '^' 保持 ID 不变，并让程序输出 genes_vs_motifs。
python "${CREATE_DB}" \
  -f "${REF}/Rice_gene_tss_updown3k.fasta" \
  -M "${REF}/motifs_cb_format" \
  -m "${REF}/Rice_cisbp_motifs_list.txt" \
  -o "${DB_PREFIX}" \
  -g '^' \
  -t "${SLURM_CPUS_PER_TASK}" \
  -s 42

[[ -s "${RANKINGS}" ]] || { echo "建库结束，但未找到非空 rankings.feather" >&2; exit 1; }
echo "完成：${RANKINGS}"
