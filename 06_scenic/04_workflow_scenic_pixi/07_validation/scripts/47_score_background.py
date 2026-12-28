"""第 47B 步。对全部候选及匹配背景应用同一套第 45、46 步规则。
用法 47_score_background.py rice 07_validation/enrichment/rice/match 07_validation/enrichment/rice/score
完成后查看 by_gene.tsv，再运行只读复检。
"""
import csv
import gzip
import math
from bisect import bisect_left
from collections import defaultdict
from itertools import combinations, product
from pathlib import Path
from statistics import median
from sys import argv, exit

import pyBigWig

if len(argv) != 4:
    exit(__doc__)
run, match, out = argv[1], Path(argv[2]), Path(argv[3])
if out.exists() or out.is_symlink():
    exit(f"{out} 已存在，请换目录。")
tables = Path("01_reference/tables")
raw = Path("01_reference/raw/GSE299004")
val = Path("07_validation")


def read(path):
    with path.open() as f:
        yield from csv.DictReader(f, delimiter="\t")


def write(name, fields, rows):
    with (out / name).open("x", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


# 1. 每个 TF 内每个基因只出现一次。无匹配候选也要回查上游，置换时再排除。
genes = defaultdict(set)
cases = set()
for row in read(match / "matches.tsv"):
    tf, gene = row["TF"], row["gene"]
    if gene == tf or gene in genes[tf] or (row["rank"] == "0") != (row["target"] == gene):
        exit(f"配对或背景重复 {tf} {gene}")
    genes[tf].add(gene)
    if row["rank"] == "0":
        cases.add((tf, gene))
assays = defaultdict(dict)
tracks = {}
for folder, table in [("bigWig","09_GSE299004_samples.tsv"), ("controls","10_GSE299004_controls.tsv")]:
    for r in read(tables / table):
        sample = r["gsm"]
        name = f"{sample}_{r['geo_title']}"
        tracks[sample] = r["plate_id"], raw / folder / (name + "_dedup_norm.bw"), int(r["bigWig_bytes"])
        if folder == "bigWig":
            tf = r["tf_transcript_id"].split(".")[0]
            assays[tf][sample] = raw / "narrowPeak" / (name + "_peaks.narrowPeak.gz"), int(r["narrowPeak_bytes"])
negatives = {}
for r in read(tables / "10_GSE299004_sample_controls.tsv"):
    sample = r["sample_gsm"]
    ids = r["control_gsms"].split(",")
    if (not ids or len(set(ids)) != int(r["control_count"]) or len(ids) != len(set(ids))
            or any(tracks[g][0] != r["plate_id"] for g in [sample] + ids)):
        exit(f"对照与板号不符 {sample}")
    negatives[sample] = ids
eligible = {tf for tf, group in assays.items() if len({tracks[g][0] for g in group}) >= 2}
upstream = {(r["TF"],r["target"]): r for r in read(val / "signal" / run / "by_edge.tsv")
            if r["TF"] in eligible}
grades = {(r["TF"],r["target"]): r["grade"] for r in read(val / "evidence" / run / "graded_edges.tsv")
          if r["TF"] in eligible}
if not cases or cases != upstream.keys() or not grades.keys() <= cases or not genes.keys() <= eligible:
    exit("候选范围与第 45、46 步不一致。")

# 2. 对每个原峰查找峰顶覆盖的全部启动子，先数归属数，再选本步基因。
windows = defaultdict(list)
bed = {}
with Path("02_database/promoters/promoters.bed").open() as f:
    for chrom, a, b, gene, _, strand in csv.reader(f, delimiter="\t"):
        bed[gene] = chrom, int(a), int(b)
        windows[chrom].append((int(a), int(b), gene))
width = max(b-a for chrom,a,b in bed.values())
for group in windows.values():
    group.sort()
tops = defaultdict(list)
wanted = defaultdict(set)
summits = []
for tf in sorted(genes):
    for gsm, (path, size) in sorted(assays[tf].items()):
        for track in [gsm] + negatives[gsm]:
            wanted[track].update(genes[tf])
        if path.stat().st_size != size:
            exit(f"峰文件大小不符 {gsm}")
        with gzip.open(path, "rt") as f:
            for number, r in enumerate(csv.reader(f, delimiter="\t"), 1):
                chrom = r[0].replace("chr", "Chr")
                a, b, offset = int(r[1]), int(r[2]), int(r[9])
                if offset == -1:
                    continue
                top = a + offset
                if chrom not in windows or not 0 <= a <= top < b:
                    exit(f"峰顶异常 {gsm} {number}")
                w = windows[chrom]
                lo = bisect_left(w, (top-width+1,))
                hi = bisect_left(w, (top+1,))
                owners = [g for left,right,g in w[lo:hi] if right > top]
                for g in owners:
                    if g in genes[tf]:
                        tops[tf,g,gsm].append((a,b,top,len(owners)))
                        summits.append([tf,g,gsm,number,chrom,a,b,top,len(owners)])

# 3. 读取整个启动子的逐碱基均值，包括真零。缺测或负值不当成零。
means = {}
for gsm, queries in sorted(wanted.items()):
    plate, path, size = tracks[gsm]
    if path.stat().st_size != size:
        exit(f"信号文件大小不符 {gsm}")
    with pyBigWig.open(str(path)) as bw:
        for gene in sorted(queries, key=bed.get):
            chrom, a, b = bed[gene]
            values = bw.values(chrom, a, b)
            value = math.fsum(values)/(b-a)
            if len(values) != b-a or not math.isfinite(value) or min(values) < 0:
                exit(f"信号有缺测或异常 {gsm} {gene}")
            means[gsm,gene] = value


# 4. 每个 GSM 只计一次。同一对不同板的峰须同时满足峰顶、归属和信号条件。
def grade(tf, gene, good, high):
    if len(good) < 2:
        return "NONE"
    best = 4
    for i, j in combinations(good, 2):
        if tracks[i][0] == tracks[j][0]:
            continue
        for x, y in product(tops[tf,gene,i], tops[tf,gene,j]):
            left, right = max(x[0],y[0]), min(x[1],y[1])
            if left < right:
                best = min(best, 3)
            if left <= x[2] < right and left <= y[2] < right and x[3] == y[3] == 1:
                best = 2
                if i in high and j in high:
                    return "P1"
    return f"P{best}"


by_sample, by_gene = [], []
for tf in sorted(genes):
    for gene in sorted(genes[tf]):
        count = 0
        good, high = [], set()
        for sample in sorted(assays[tf]):
            controls = negatives[sample]
            values = [means[g,gene] for g in controls]
            mid, maximum = median(values), max(values)
            x = means[sample,gene]
            num = len(tops[tf,gene,sample])
            if num:
                count += 1
                if x > mid:
                    good.append(sample)
                if x > maximum:
                    high.add(sample)
            by_sample.append([tf,gene,sample,tracks[sample][0],num,x,",".join(controls),
                              ",".join(map(str,values)),mid,maximum])
        level = grade(tf,gene,good,high)
        pair = tf,gene
        if pair in cases:
            old = upstream[pair]
            if (int(old["summit_profiles"]) != count or int(old["summit_above_median_profiles"]) != len(good)
                    or level != grades.get(pair,"NONE")):
                exit(f"候选判定与第 45、46 步不一致 {tf} {gene}")
        by_gene.append([tf,gene,count,len(good),level])

out.mkdir(parents=True)
write("summits.tsv","TF gene gsm peak_row chrom start0 end0 summit0 promoters",summits)
write("by_sample.tsv","TF gene gsm plate n_peaks mean controls control_means median maximum",by_sample)
write("by_gene.tsv","TF gene summit_profiles supporting_profiles grade",by_gene)
print("DONE  47B  scored",len(by_gene),"candidate checks",len(cases),"tracks",len(wanted),
      "sample rows",len(by_sample),"summits",len(summits))
