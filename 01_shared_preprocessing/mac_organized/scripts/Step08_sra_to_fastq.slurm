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
# Step 8：提交单节点任务，在 singlecell 环境中转换全部 SRR。
# 默认每批 4 个 SRR，各工具线程参数为 16。
# 提交前须先创建 ROOT/logs，Slurm 才能打开日志文件。
# ============================================================

export ROOT="/public/home/liuzhongpeng/rice_singlecell_atlas"
MAMBA="${MAMBA:-$HOME/.local/bin/micromamba}"
export JOBS="${JOBS:-4}"
export THREADS="${THREADS:-16}"

cd "$ROOT"
[[ -x "$MAMBA" ]] || { echo "[ERROR] micromamba 不存在或不能执行：$MAMBA"; exit 1; }

"$MAMBA" run -n singlecell bash "$ROOT/rice_analysis_2026/shared_preprocessing/scripts/Step08_sra_to_fastq.sh"
