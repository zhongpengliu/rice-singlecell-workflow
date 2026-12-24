#!/bin/bash
#SBATCH -J v2_01_tss
#SBATCH -p Fast
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -t 00:30:00
#SBATCH -o /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/logs/01_tss_%j.out
#SBATCH -e /public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep/logs/01_tss_%j.err
set -euo pipefail
PY=/public/home/liuzhongpeng/.local/share/mamba/envs/singlecell/bin/python
P=/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep
echo "start $(date '+%F %T') on $(hostname)"
$PY $P/scripts/01_extract_tss_fasta.py
echo "--- summary"
cat $P/02_cistarget_db/01_tss/tss_summary.txt
echo "--- first record"
head -n 3 $P/02_cistarget_db/01_tss/Rice_gene_tss.fasta
grep -c '^>' $P/02_cistarget_db/01_tss/Rice_gene_tss.fasta
ls -lh $P/02_cistarget_db/01_tss/
echo "end $(date '+%F %T')"
