#!/bin/bash
#SBATCH -J v2_04_combined
#SBATCH -p Fast
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -t 01:00:00
#SBATCH -o /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/logs/04_combined_%j.out
#SBATCH -e /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/logs/04_combined_%j.err
# 04 合并 motif 来源（来源列表见 config.yaml 的 motif_sources）：4 个小步骤依次运行，任一步报错即停止。
# 默认用 scripts/config.yaml 和 scripts/；测试时可换：sbatch --export=ALL,CONFIG=test.yaml,SCRIPTS_DIR=/path/scripts run_04_combined.slurm
set -euo pipefail
PY=/public/home/liuzhongpeng/.local/share/mamba/envs/singlecell/bin/python
S=${SCRIPTS_DIR:-/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/scripts}
CONFIG=${CONFIG:-$S/config.yaml}
SING=$($PY $S/config_utils.py "$CONFIG" software.singularity)
IMG=$($PY $S/config_utils.py "$CONFIG" software.pyscenic_image)
FINAL=$($PY $S/config_utils.py "$CONFIG" outputs.combined_final)
echo "start $(date '+%F %T') on $(hostname)  config=$CONFIG"
for s in 01_check_motif_sources 02_compare_motif_sources 03_build_combined_reference 04_validate_combined_reference; do
  echo "=== $s $(date '+%T')"
  $PY $S/04_combined/$s.py --config "$CONFIG"
done
# 用 pySCENIC 0.12.1 自己的函数读取注释表，确认 ctx 能读（默认阈值与 D-only 阈值各一次）
echo "=== pySCENIC load_motif_annotations $(date '+%T')"
$SING exec -B /public $IMG python -c "
from pyscenic.utils import load_motif_annotations
f='$FINAL/motif_annotations.tbl'
a=load_motif_annotations(f)
b=load_motif_annotations(f, orthologous_identity_threshold=1.0)
print('默认阈值读取 motif–TF:', len(a), ' TF:', a.index.get_level_values(0).nunique(), ' motif:', a.index.get_level_values(1).nunique())
print('identity>=1 (D-only) motif–TF:', len(b), ' TF:', b.index.get_level_values(0).nunique())
" 2>&1 | grep -v '^INFO:'
for k in combined_sources combined_matrices combined_final combined_validation; do
  d=$($PY $S/config_utils.py "$CONFIG" outputs.$k)
  for f in "$d"/*summary.txt "$d"/validation_report.txt; do [ -f "$f" ] && { echo "== $f"; cat "$f"; }; done
done
echo "end $(date '+%F %T')"
