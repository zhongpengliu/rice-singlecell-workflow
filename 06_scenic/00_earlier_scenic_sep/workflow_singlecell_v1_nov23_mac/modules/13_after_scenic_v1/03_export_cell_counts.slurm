#!/usr/bin/env bash
#SBATCH --job-name=Rice_cell_counts
#SBATCH -p Normal
#SBATCH --cpus-per-task=1
#SBATCH --mem=120G
#SBATCH --time=08:00:00
#SBATCH -o logs/Rice_cell_counts.%j.out
#SBATCH -e logs/Rice_cell_counts.%j.err
set -euo pipefail
# 参数 1 为项目 YAML 绝对路径，参数 2 为单个器官。一次只导出一个器官。
config=${1:?请给出项目 YAML 绝对路径}
organ=${2:?请给出器官名}
root=$(dirname "$config")
rscript=$(python3 "$root/modules/config_utils.py" "$config" software.rscript)
exec "$rscript" "$root/modules/13_after_scenic_v1/03_export_cell_counts.R" "$config" "$organ"
