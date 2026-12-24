#!/bin/bash
# 04 GRN 验证：全部种子跑完后运行（可用 --dependency=afterok:<数组作业号>）。
# 资源：每次运行约 2,500 万条边，读入约 1–2 GB；10 次运行同时保留 importance 序列约 10–20 GB → 申请 4 CPU / 64G / 2 小时。
#SBATCH -J v2_04_grn_val
#SBATCH -p Normal
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH --mem=64G
#SBATCH -t 02:00:00
#SBATCH -o /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/logs/04_grn_validate_%j.out
#SBATCH -e /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/logs/04_grn_validate_%j.err
set -euo pipefail
PY=/public/home/liuzhongpeng/.local/share/mamba/envs/singlecell/bin/python
S=/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/scripts
CONFIG=${CONFIG:-$S/config.yaml}
SING=$($PY $S/config_utils.py "$CONFIG" software.singularity)
IMG=$($PY $S/config_utils.py "$CONFIG" software.pyscenic_image)
export OMP_NUM_THREADS=4 HDF5_USE_FILE_LOCKING=FALSE
echo "start $(date '+%F %T') on $(hostname)"
$SING exec -B /public $IMG python $S/04_grn/02_validate_grn.py --config "$CONFIG"
echo "end $(date '+%F %T')"
