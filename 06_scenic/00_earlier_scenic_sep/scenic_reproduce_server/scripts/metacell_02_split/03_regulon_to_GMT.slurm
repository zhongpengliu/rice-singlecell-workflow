#!/usr/bin/env bash
#SBATCH --job-name=Rice_Regulon_GMT
#SBATCH -p Low
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=1-00:00:00
#SBATCH -o /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/logs/metacell_02_split/gmt.%j.out
#SBATCH -e /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/logs/metacell_02_split/gmt.%j.err

set -euo pipefail

source /public/home/liuzhongpeng/miniconda3/etc/profile.d/conda.sh
conda activate /public/home/liuzhongpeng/miniconda3/envs/singularity

# 功能：整理 ctx 结果，导出至少含 10 个靶基因的 regulon。
# 输入：results_metacells/02_ctx_regulons.tsv。
# 输出：results_metacells/02_ctx.regulons.gmt 和 02_ctx.regulons.txt。
SCENIC="/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce"
IMAGE="/public/home/liuzhongpeng/sif/aertslab-pyscenic-0.12.1.sif"
SCRIPT="${SCENIC}/scripts/metacell_02_split/regulon2gmt.py"
GMT="${SCENIC}/results_metacells/02_ctx.regulons.gmt"
TXT="${SCENIC}/results_metacells/02_ctx.regulons.txt"

# 新目录中的 regulon2gmt.py 是原文件的完整副本。
# GMT 或 TXT 缺失时重新导出两种格式。
if [[ ! -s "${GMT}" || ! -s "${TXT}" ]]; then
  singularity exec --bind /public:/public "${IMAGE}" \
    python "${SCRIPT}"
fi

echo "Regulon GMT：${GMT}"
echo "Regulon TXT：${TXT}"
