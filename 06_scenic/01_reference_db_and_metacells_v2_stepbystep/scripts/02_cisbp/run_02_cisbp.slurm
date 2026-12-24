#!/bin/bash
#SBATCH -J v2_02_cisbp
#SBATCH -p Fast
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -t 01:00:00
#SBATCH -o /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/logs/02_cisbp_%j.out
#SBATCH -e /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/logs/02_cisbp_%j.err
set -euo pipefail
PY=/public/home/liuzhongpeng/.local/share/mamba/envs/singlecell/bin/python
S=/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/scripts
O=/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/02_cistarget_db/02_cisbp
echo "start $(date '+%F %T') on $(hostname)"
for s in 01_extract_CISBP_motif_TF_records 02_map_CISBP_TFs_to_MSU7 03_check_CISBP_motifs_and_PWM 04_build_CISBP_cb_and_annotations; do
  echo "=== $s $(date '+%T')"
  $PY $S/02_cisbp/$s.py --config $S/config.yaml
done
for f in $O/01_records/01_summary.txt $O/02_mapping/02_summary.txt $O/03_checked/03_summary.txt $O/04_final/summary.txt; do echo "== $f"; cat $f; done
echo "== orthologous_identity counts"
awk -F'\t' 'NR>1{c[$10]++} END{for(k in c) print k, c[k]}' $O/04_final/motif_annotations.tbl
echo "end $(date '+%F %T')"
