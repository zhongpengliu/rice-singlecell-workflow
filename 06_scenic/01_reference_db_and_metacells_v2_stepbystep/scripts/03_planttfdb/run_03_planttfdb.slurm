#!/bin/bash
#SBATCH -J v2_03_planttfdb
#SBATCH -p Fast
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -t 01:00:00
#SBATCH -o /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/logs/03_planttfdb_%j.out
#SBATCH -e /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/logs/03_planttfdb_%j.err
# 03 PlantTFDB：依次运行 4 个小步骤；任何一步报错就停止（set -e）。
set -euo pipefail
PY=/public/home/liuzhongpeng/.local/share/mamba/envs/singlecell/bin/python
S=/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/scripts
O=/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/02_cistarget_db/03_planttfdb
echo "start $(date '+%F %T') on $(hostname)"
for s in 01_extract_PlantTFDB_motif_TF_records 02_extract_PlantTFDB_motif_matrices 03_check_PlantTFDB_MSU7_inputs 04_build_PlantTFDB_cb_and_annotations; do
  echo "=== $s $(date '+%T')"
  $PY $S/03_planttfdb/$s.py --config $S/config.yaml
done
for f in $O/01_records/01_summary.txt $O/02_matrices/02_summary.txt $O/03_checked/03_summary.txt $O/04_final/summary.txt; do echo "== $f"; cat "$f"; done
echo "== orthologous_identity counts"
awk -F'\t' 'NR>1{c[$10]++} END{for(k in c) print k, c[k]}' $O/04_final/motif_annotations.tbl
echo "end $(date '+%F %T')"
