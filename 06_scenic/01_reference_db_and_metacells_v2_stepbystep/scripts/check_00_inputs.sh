#!/bin/bash
set -uo pipefail
ROOT=/public/home/liuzhongpeng/rice_singlecell_atlas
V2=$ROOT/scenic_v2_stepbystep
NOTES=$V2/00_notes
IN=$V2/01_inputs
mkdir -p "$NOTES" "$IN"
LOG=$NOTES/00_inputs_check.log
exec > >(tee "$LOG") 2>&1

echo "==== 00_inputs 核对  $(date '+%F %T %Z')  host=$(hostname) ===="
echo

check_path() {
  local label="$1" path="$2"
  echo "-------- $label --------"
  echo "PATH: $path"
  if [[ -d $path ]]; then
    echo "STATUS: OK (directory)"
    echo "SIZE: $(du -sh "$path" | awk '{print $1}')"
    echo "FILES_TOPLEVEL: $(find "$path" -maxdepth 1 -type f | wc -l)"
  elif [[ -f $path ]]; then
    echo "STATUS: OK (file)"
    ls -lh "$path" | awk '{print "SIZE: "$5, "  DATE: "$6,$7,$8, "  PERM: "$1}'
    file -b "$path" 2>/dev/null || true
  else
    echo "STATUS: MISSING"
  fi
}

echo "################ 1. MSU7 参考基因组 ################"
GENOME=$ROOT/reference/MSU7/MSU7/fasta/genome.fa
GTF=$ROOT/reference/MSU7/MSU7/genes/genes.gtf.gz
MSU_RAW=$ROOT/reference/MSU7/raw/osa1_r7.all_models.gtf
check_path genome_fasta "$GENOME"
if [[ -f $GENOME ]]; then
  echo "FASTA_ENTRIES: $(grep -c '^>' "$GENOME")"
  echo "FASTA_HEADERS:"
  grep '^>' "$GENOME"
  echo "CHROM_LENGTHS:"
  awk '/^>/ {if (n) print name, n; name=substr($0,2); n=0; next} {n+=length($0)} END {print name, n}' "$GENOME"
fi
echo
check_path tss_gtf "$GTF"
if [[ -f $GTF ]]; then
  echo "GTF_FIRST_5_NONCOMMENT:"
  zcat "$GTF" | awk 'NR<=20 && $1 !~ /^#/' | head -5
  echo "FEATURE_COUNTS:"
  zcat "$GTF" | awk '$1 !~ /^#/ {c[$3]++} END {for (k in c) print k, c[k]}' | sort
  echo "GENE_FEATURES: $(zcat "$GTF" | awk '$1 !~ /^#/ && $3=="gene" {n++} END {print n+0}')"
  echo "UNIQUE_GENE_ID:"
  zcat "$GTF" | awk '$1 !~ /^#/ && $3=="gene" {
      if (match($0, /gene_id "([^"]+)"/, a)) g[a[1]]=1
    } END {print length(g)}'
  echo "GENE_ID_PREFIXES:"
  zcat "$GTF" | awk '$1 !~ /^#/ && $3=="gene" {
      if (match($0, /gene_id "([^"]+)"/, a)) {
        id=a[1]; sub(/[0-9].*/,"",id); p[id]++
      }
    } END {for (k in p) print k, p[k]}'
  echo "CHROMOSOMES_IN_GENE_FEATURES:"
  zcat "$GTF" | awk '$1 !~ /^#/ && $3=="gene" {c[$1]++} END {for (k in c) print k, c[k]}' | sort
fi
echo
check_path msu7_gtf "$MSU_RAW"
if [[ -f $MSU_RAW ]]; then
  echo "RAW_GTF_FIRST_5_NONCOMMENT:"
  awk 'NR<=30 && $1 !~ /^#/' "$MSU_RAW" | head -5
  echo "FEATURE_COUNTS:"
  awk '$1 !~ /^#/ {c[$3]++} END {for (k in c) print k, c[k]}' "$MSU_RAW" | sort
  echo "UNIQUE_GENE_LIKE_IDS (mRNA/gene/transcript):"
  awk '$1 !~ /^#/ && ($3=="gene" || $3=="mRNA" || $3=="transcript") {
      if (match($0, /ID=([^;]+)/, a)) id=a[1];
      else if (match($0, /gene_id "([^"]+)"/, a)) id=a[1];
      else next
      g[id]=1
    } END {print length(g)}'
  echo "ATTRIBUTE_SAMPLE (first gene/mRNA line):"
  awk '$1 !~ /^#/ && ($3=="gene" || $3=="mRNA" || $3=="transcript") {print; exit}' "$MSU_RAW"
fi
echo
echo "MSU7 目录概览:"
ls -la $ROOT/reference/MSU7/ | head
ls $ROOT/reference/MSU7/MSU7/ 2>/dev/null
echo

echo "################ 2. RAP-MSU 对照表 ################"
RAP=$ROOT/scenic_reproduce/reference/MSU7_motif_inputs/04_MSU7_ID_mapping/RAP-MSU.txt.gz
check_path rap_msu "$RAP"
if [[ -f $RAP ]]; then
  echo "FIRST_10:"
  zcat "$RAP" | head -10
  echo "N_LINES: $(zcat "$RAP" | wc -l)"
  echo "N_COLS (first data line): $(zcat "$RAP" | awk 'NF>0{print NF; exit}')"
  echo "MAPPING_STATS:"
  zcat "$RAP" | awk -F'\t' '
    NF==0 {next}
    {
      rap=$1; msu=$2
      total++
      if (msu=="" || msu=="None" || msu=="none" || msu=="NA") none++
      else if (msu ~ /,/) multi++
      else one++
    }
    END {
      print "total", total+0
      print "one_to_one", one+0
      print "one_to_many_or_comma", multi+0
      print "none_or_empty", none+0
    }'
  echo "EXAMPLE_NONE:"; zcat "$RAP" | awk -F'\t' '$2=="" || $2=="None" || $2=="none" || $2=="NA" {print; if(++n>=3) exit}'
  echo "EXAMPLE_MULTI:"; zcat "$RAP" | awk -F'\t' '$2 ~ /,/ {print; if(++n>=3) exit}'
fi
echo
echo "ID mapping 目录:"
ls -la $ROOT/scenic_reproduce/reference/MSU7_motif_inputs/04_MSU7_ID_mapping/ 2>/dev/null || true
echo

echo "################ 3. CIS-BP 3.10 ################"
CISDIR=$ROOT/scenic_reproduce/reference/CISBP_3.10_rice
CISREC=$CISDIR/original/TF_Information_all_motifs_plus.txt
CISPWM=$CISDIR/original/pwms_all_motifs
check_path cisbp_dir "$CISDIR"
ls -la "$CISDIR" || true
ls -la "$CISDIR/original" 2>/dev/null || true
check_path cisbp_records "$CISREC"
if [[ -f $CISREC ]]; then
  echo "HEADER:"
  head -1 "$CISREC"
  echo "N_LINES_INCL_HEADER: $(wc -l < "$CISREC")"
  echo "N_DATA_ROWS: $(awk "NR>1" "$CISREC" | wc -l)"
  python3 - << 'PY'
import collections, os
p=os.environ.get("CISREC") or "/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/reference/CISBP_3.10_rice/original/TF_Information_all_motifs_plus.txt"
with open(p, encoding="utf-8", errors="replace") as f:
    header=f.readline().rstrip("\n").split("\t")
    print("N_COLS", len(header))
    print("COLUMNS", " | ".join(header))
    rows=[]
    for line in f:
        if not line.strip():
            continue
        rows.append(line.rstrip("\n").split("\t"))
print("N_ROWS", len(rows))
# try common column names
idx={n:i for i,n in enumerate(header)}
def col(*names):
    for n in names:
        if n in idx: return idx[n]
    # case-insensitive
    low={k.lower():v for k,v in idx.items()}
    for n in names:
        if n.lower() in low: return low[n.lower()]
    return None
c_tf=col("TF_Name","TF_ID","TF","DBID","Motif_TF")
c_id=col("TF_ID","DBID")
c_name=col("TF_Name")
c_motif=col("Motif_ID","Motif_Name")
c_status=col("TF_Status","Motif_Type","Motif_Status")
c_species=col("TF_Species","Species")
c_family=col("Family","TF_Family")
print("RESOLVED", dict(tf=header[c_tf] if c_tf is not None else None,
                       tf_id=header[c_id] if c_id is not None else None,
                       tf_name=header[c_name] if c_name is not None else None,
                       motif=header[c_motif] if c_motif is not None else None,
                       status=header[c_status] if c_status is not None else None,
                       species=header[c_species] if c_species is not None else None,
                       family=header[c_family] if c_family is not None else None))
def count(col_i, top=15):
    c=collections.Counter()
    for r in rows:
        if col_i is None or col_i>=len(r):
            c["<missing>"]+=1
        else:
            c[r[col_i] or "<empty>"]+=1
    print("VALUE_COUNTS")
    for k,v in c.most_common(top):
        print(f"  {v}\t{k}")
    print("  UNIQUE", len(c))
if c_status is not None:
    print("BY_STATUS")
    count(c_status, 20)
if c_species is not None:
    print("BY_SPECIES")
    count(c_species, 20)
if c_family is not None:
    print("BY_FAMILY_TOP")
    count(c_family, 15)
if c_motif is not None:
    motifs=set(r[c_motif] for r in rows if c_motif<len(r) and r[c_motif])
    print("UNIQUE_MOTIF_ID", len(motifs))
if c_name is not None:
    print("UNIQUE_TF_NAME", len(set(r[c_name] for r in rows if c_name<len(r) and r[c_name])))
if c_id is not None:
    print("UNIQUE_TF_ID", len(set(r[c_id] for r in rows if c_id<len(r) and r[c_id])))
# rice-related species filter hint
if c_species is not None:
    rice=0
    for r in rows:
        sp=r[c_species] if c_species<len(r) else ""
        if "sativa" in sp.lower() or sp in ("Oryza_sativa","Oryza sativa"):
            rice+=1
    print("ROWS_ORYZA_SATIVA_LIKE", rice)
print("FIRST_3_ROWS")
for r in rows[:3]:
    print("\t".join(r[:min(12,len(r))]))
PY
fi
echo
check_path cisbp_pwm_dir "$CISPWM"
if [[ -d $CISPWM ]]; then
  echo "PWM_FILES: $(find "$CISPWM" -type f | wc -l)"
  echo "PWM_EXT:"
  find "$CISPWM" -type f -printf '%f\n' | sed 's/.*\.//' | sort | uniq -c | sort -nr | head
  echo "EMPTY_PWM_FILES: $(find "$CISPWM" -type f -size 0 | wc -l)"
  echo "EXAMPLE_PWM:"
  f=$(find "$CISPWM" -type f -size +0 | head -1)
  echo "FILE: $f"
  head -20 "$f"
fi
echo

echo "################ 4. PlantTFDB v5 ################"
PLDIR=$ROOT/scenic_reproduce/reference/PlantTFDB_v5_rice
MEME=$PLDIR/original/Osj_TF_binding_motifs.meme.gz
INFO=$PLDIR/original/Osj_TF_binding_motifs_information.txt
TFLIST=$PLDIR/original/Osj_TF_list.txt.gz
check_path planttfdb_dir "$PLDIR"
ls -la "$PLDIR" || true
ls -la "$PLDIR/original" 2>/dev/null || true
check_path plant_meme "$MEME"
if [[ -f $MEME ]]; then
  echo "MEME_HEADER:"
  zcat "$MEME" | head -20
  echo "N_MOTIF: $(zcat "$MEME" | grep -c '^MOTIF ' || true)"
  echo "MOTIF_ID_EXAMPLES:"
  zcat "$MEME" | awk '/^MOTIF /{print; if(++n>=8) exit}'
fi
echo
check_path plant_info "$INFO"
if [[ -f $INFO ]]; then
  echo "HEADER: $(head -1 "$INFO")"
  echo "N_LINES_INCL_HEADER: $(wc -l < "$INFO")"
  echo "FIRST_5:"
  head -6 "$INFO"
  python3 - << 'PY'
import collections
p="/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/reference/PlantTFDB_v5_rice/original/Osj_TF_binding_motifs_information.txt"
with open(p, encoding="utf-8", errors="replace") as f:
    header=f.readline().rstrip("\n").split("\t")
    rows=[line.rstrip("\n").split("\t") for line in f if line.strip()]
print("N_COLS", len(header), "COLUMNS", " | ".join(header))
print("N_ROWS", len(rows))
idx={n:i for i,n in enumerate(header)}
for col in header:
    c=collections.Counter(r[idx[col]] if idx[col]<len(r) else "<missing>" for r in rows)
    if 1 < len(c) <= 30:
        print(f"COUNTS[{col}] unique={len(c)}")
        for k,v in c.most_common(20):
            print(f"  {v}\t{k}")
    else:
        print(f"COUNTS[{col}] unique={len(c)} top:")
        for k,v in c.most_common(8):
            print(f"  {v}\t{k}")
PY
fi
echo
check_path plant_tf_list "$TFLIST"
if [[ -f $TFLIST ]]; then
  echo "FIRST_10:"
  zcat "$TFLIST" | head -10
  echo "N_LINES: $(zcat "$TFLIST" | wc -l)"
  python3 - << 'PY'
import collections, gzip
p="/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/reference/PlantTFDB_v5_rice/original/Osj_TF_list.txt.gz"
with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
    first=f.readline()
    # detect header
    rows=[]
    header=None
    if "\t" in first and not first.startswith("Os") and not first.startswith("LOC"):
        header=first.rstrip("\n").split("\t")
        for line in f:
            if line.strip():
                rows.append(line.rstrip("\n").split("\t"))
    else:
        rows.append(first.rstrip("\n").split("\t"))
        for line in f:
            if line.strip():
                rows.append(line.rstrip("\n").split("\t"))
print("HAS_HEADER", bool(header), "HEADER", header)
print("N_ROWS", len(rows), "N_COLS", len(rows[0]) if rows else 0)
if header:
    print("COLUMNS", " | ".join(header))
    idx={n:i for i,n in enumerate(header)}
    for col in header:
        c=collections.Counter(r[idx[col]] if idx[col]<len(r) else "<missing>" for r in rows)
        if len(c)<=40:
            print(f"COUNTS[{col}] unique={len(c)}")
            for k,v in c.most_common(25):
                print(f"  {v}\t{k}")
        else:
            print(f"COUNTS[{col}] unique={len(c)} top:")
            for k,v in c.most_common(8):
                print(f"  {v}\t{k}")
else:
    print("COL0_EXAMPLES", [r[0] for r in rows[:5]])
    print("UNIQUE_COL0", len(set(r[0] for r in rows)))
PY
fi
echo

echo "################ 5. Step14 表达对象 ################"
RDS=$ROOT/results/analysis_2026/step14_merge_replicates_author_arc_raw/annotated_list.rds
STEP14=$(dirname "$RDS")
check_path seurat_rds "$RDS"
echo "STEP14 目录:"
ls -lh "$STEP14"
echo
echo "CELL_COUNT_SUMMARY:"
cat "$STEP14/cell_count_summary.csv"
echo
python3 - << 'PY'
import csv, collections, os
base="/public/home/liuzhongpeng/rice_singlecell_atlas/results/analysis_2026/step14_merge_replicates_author_arc_raw"
organs=["Culm","Flag_Leaf","Leaf","Root","SAM","Tiller_Bud","SP","Spikelet"]
print("ORGAN\tCELL_TYPE\tTOTAL\tREP1\tREP2")
grand=0
types=collections.Counter()
small=[]
for o in organs:
    path=os.path.join(base,o,"cell_type_counts_by_replicate.csv")
    by=collections.defaultdict(dict)
    with open(path, newline="") as f:
        r=csv.DictReader(f)
        for row in r:
            ct=row["cell_type"]; samp=row["sample"]; freq=int(row["Freq"])
            by[ct][samp]=freq
    organ_total=0
    for ct, samps in sorted(by.items()):
        vals=list(samps.values())
        tot=sum(vals)
        organ_total += tot
        types[(o,ct)]=tot
        # try ident reps
        r1=r2=""
        for k,v in samps.items():
            if "Rep1" in k: r1=v
            elif "Rep2" in k: r2=v
        print(f"{o}\t{ct}\t{tot}\t{r1}\t{r2}")
        if tot < 200:
            small.append((o,ct,tot,r1,r2))
    print(f"{o}\tALL\t{organ_total}\t\t")
    grand += organ_total
print(f"ALL\tALL\t{grand}\t\t")
print("N_ORGAN_CELLTYPE_COMBOS", len(types))
print("COMBOS_LT_200_CELLS", len(small))
for x in small:
    print("  SMALL", x[0], x[1], "n=", x[2], "rep1", x[3], "rep2", x[4])
print("COMBOS_LT_50_CELLS")
for (o,ct),n in sorted(types.items(), key=lambda kv: kv[1]):
    if n<50:
        print(f"  {o} {ct} {n}")
PY
echo
echo "AUTHOR_ANNOTATIONS:"
ls -lh $ROOT/results/analysis_2026/step13_author_cells_arc_raw/author_cell_annotations.csv $ROOT/results/analysis_2026/step13_author_cells_arc_raw/retained_cell_annotations.csv
echo

echo "################ 6. 软件环境 ################"
SING=/public/home/liuzhongpeng/miniconda3/envs/singularity/bin/singularity
SIF=/public/home/liuzhongpeng/sif/aertslab-pyscenic-0.12.1.sif
RSC=/public/home/liuzhongpeng/.local/share/mamba/envs/singlecell/bin/Rscript
PYCT=/public/home/liuzhongpeng/.local/share/mamba/envs/create_cistarget_databases/bin/python
CTTOOLS=$ROOT/scenic_reproduce/tools/create_cisTarget_databases
check_path singularity "$SING"
if [[ -x $SING ]]; then
  "$SING" --version 2>&1 | head -5
fi
check_path pyscenic_image "$SIF"
if [[ -x $SING && -f $SIF ]]; then
  echo "SIF inspect (short):"
  "$SING" inspect "$SIF" 2>&1 | head -40 || true
fi
check_path rscript "$RSC"
if [[ -x $RSC ]]; then
  "$RSC" --version 2>&1 | head -5
  "$RSC" -e 'cat("Seurat", as.character(packageVersion("Seurat")), "\n"); cat("arrow", as.character(packageVersion("arrow")), "\n"); cat("SCopeLoomR", as.character(packageVersion("SCopeLoomR")), "\n"); cat("yaml", as.character(packageVersion("yaml")), "\n")' 2>&1 | tail -20
fi
check_path cistarget_python "$PYCT"
if [[ -x $PYCT ]]; then
  "$PYCT" -V
  "$PYCT" -c 'import sys; print("executable", sys.executable)'
fi
check_path cistarget_tools "$CTTOOLS"
if [[ -d $CTTOOLS ]]; then
  ls -la "$CTTOOLS"
fi
echo
echo "Host python / modules hint:"
python3 --version 2>&1 || true
which python3
echo
echo "==== DONE $(date '+%F %T %Z') ===="
