#!/usr/bin/env bash

#SBATCH --job-name=rice_sra2fq
#SBATCH -p Low
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --cpus-per-task=64
#SBATCH --mem=300G
#SBATCH --time=10-00:00:00
#SBATCH -o /public/home/liuzhongpeng/rice_singlecell_atlas/logs/sra2fastq.%j.out
#SBATCH -e /public/home/liuzhongpeng/rice_singlecell_atlas/logs/sra2fastq.%j.err

set -euo pipefail

# ============================================================
# Step 8：SRA → FASTQ
#
# 4个SRR并发 × 16线程 = 64 CPU
# ============================================================


# ------------------------------------------------------------
# 8.1 参数
# ------------------------------------------------------------

ROOT="/public/home/liuzhongpeng/rice_singlecell_atlas"
MAMBA="$HOME/.local/bin/micromamba"

cd "$ROOT"

mkdir -p logs


# ------------------------------------------------------------
# 8.2 运行
# ------------------------------------------------------------

"$MAMBA" run -n singlecell \
    bash "$ROOT/08_sra_to_fastq.sh"

