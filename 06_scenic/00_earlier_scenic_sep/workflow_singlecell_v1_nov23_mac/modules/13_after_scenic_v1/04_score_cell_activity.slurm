#!/usr/bin/env bash
#SBATCH --job-name=Rice_cell_AUC
#SBATCH -p Normal
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH -o logs/Rice_cell_AUC.%j.out
#SBATCH -e logs/Rice_cell_AUC.%j.err
set -euo pipefail
# 参数 1 为项目 YAML 绝对路径，参数 2 为已经完成导出的器官名。
config=${1:?请给出项目 YAML 绝对路径}
organ=${2:?请给出器官名}
root=$(dirname "$config")
reader="$root/modules/config_utils.py"
image=$(python3 "$reader" "$config" software.pyscenic_image)
singularity=$(python3 "$reader" "$config" software.singularity)
bind=$(python3 "$reader" "$config" container_bind)
exec "$singularity" exec --bind "$bind" "$image" python \
  "$root/modules/13_after_scenic_v1/04_score_cell_activity.py" --config "$config" --organ "$organ"
