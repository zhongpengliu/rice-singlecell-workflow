#!/bin/bash
# 03 表达矩阵：01 建 metacell（R）→ 02 验证（pySCENIC 0.12.1 容器）。参数全部在 config.yaml 的 parameters.expression。
# 资源：只读检查读 RDS 用 1.9 分钟；旧版整个 metacell 步骤 5.5 分钟。申请 4 CPU / 96G / 2 小时（R 基本单线程；测试作业 77514 中 R 峰值约 13 GB，主要是读 4.7 GB RDS，全量预计 20–30 GB）。
# 测试：sbatch -p Fast ... --export=ALL,CONFIG=<测试 config> run_03_expression.slurm（测试 config 的 outputs 必须在 _scratch/）
#SBATCH -J v2_03_expression
#SBATCH -p Normal
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH --mem=96G
#SBATCH -t 02:00:00
#SBATCH -o /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/logs/03_expression_%j.out
#SBATCH -e /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/logs/03_expression_%j.err
set -euo pipefail
PY=/public/home/liuzhongpeng/.local/share/mamba/envs/singlecell/bin/python
S=/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/scripts
CONFIG=${CONFIG:-$S/config.yaml}
RSCRIPT=$($PY $S/config_utils.py "$CONFIG" software.rscript)
SING=$($PY $S/config_utils.py "$CONFIG" software.singularity)
IMG=$($PY $S/config_utils.py "$CONFIG" software.pyscenic_image)
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 HDF5_USE_FILE_LOCKING=FALSE
echo "start $(date '+%F %T') on $(hostname)  cpus=${SLURM_CPUS_PER_TASK:-?}  config=$CONFIG"
echo "=== 01_build_metacells $(date '+%T')"
$RSCRIPT $S/03_expression/01_build_metacells.R "$CONFIG"
echo "=== 02_validate_expression（pySCENIC 0.12.1 容器）$(date '+%T')"
$SING exec -B /public $IMG python $S/03_expression/02_validate_expression.py --config "$CONFIG"
ls -la "$($PY $S/config_utils.py "$CONFIG" outputs.expression)"
echo "end $(date '+%F %T')"
