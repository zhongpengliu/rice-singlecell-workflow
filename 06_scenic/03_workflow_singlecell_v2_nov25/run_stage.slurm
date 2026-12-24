#!/bin/bash
#SBATCH --job-name=Rice_v2_one_stage
#SBATCH --partition=Normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=490G
#SBATCH --time=12:00:00
#SBATCH --chdir=/public/home/liuzhongpeng/rice_singlecell_atlas_v1/workflow_singlecell_v2
#SBATCH --output=/public/home/liuzhongpeng/rice_singlecell_atlas_v1/workflow_singlecell_v2/logs/slurm.%j.out
#SBATCH --error=/public/home/liuzhongpeng/rice_singlecell_atlas_v1/workflow_singlecell_v2/logs/slurm.%j.err
set -euo pipefail
ROOT=/public/home/liuzhongpeng/rice_singlecell_atlas_v1/workflow_singlecell_v2
export PYTHONDONTWRITEBYTECODE=1
export TMPDIR="$ROOT/_scratch/tmp"
mkdir -p "$TMPDIR"
STAGE="${1:?Pass exactly one stage (e.g. 01); no full-pipeline or array mode}"
if [[ -n "${SLURM_ARRAY_TASK_ID:-}" ]]; then echo "Arrays disabled; seed1 only" >&2; exit 64; fi
exec /public/home/liuzhongpeng/.local/share/mamba/envs/singlecell/bin/python "$ROOT/workflow.py" run "$STAGE" --execute
