"""第 47B 步只读复检。启动子逐个查原始峰顶，bigWig 分段按长度加权，不导入处理脚本。
用法 check_background_dap.py rice 07_validation/enrichment/rice/match 07_validation/enrichment/rice/score
"""
import csv
import gzip
import math
from bisect import bisect_left
from collections import Counter, defaultdict
from pathlib import Path
from sys import argv, exit

import pyBigWig

if len(argv) != 4:
    exit(__doc__)
run, match, out = argv[1], Path(argv[2]), Path(argv[3])
val = Path("07_validation")
raw = Path("01_reference/raw/GSE299004")


def require(ok, label):
    if not ok:
        exit(f"FAIL  47B  {label}")


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def table(path, fields):
    rows = read(path)
    result = {tuple(r[k] for k in fields.split()): r for r in rows}
    require(len(result) == len(rows), f"{path} 主键重复")
    return result


# 上游样本、对照、候选来自第 45 步，独立于主脚本的第 09、10 步入口。
pairs = table(match/"matches.tsv", "TF gene")
profiles = defaultdict(dict)
for r in read(val/"dap"/run/"assays.tsv"):
    if r["source"] == "GSE299004":
        profiles[r["TF"]][r["sample_id"]] = r
active = {tf for tf, group in profiles.items() if len({r["plate"] for r in group.values()}) >= 2}
prior = table(val/"signal"/run/"by_sample.tsv", "TF target sample_id")
cases = {(t,g) for t,g,s in prior if t in active}
require(cases and {p for p,r in pairs.items() if r["rank"] == "0"} == cases, "候选清单")
require(all(t in active and t != g for t,g in pairs), "实验范围")
bed = {}
for r in read(Path("02_database/promoters/promoters.tsv")):
    bed[r["gene_id"]] = r["chrom"], int(r["start_1based"])-1, int(r["end_1based"])

# 1. 按一基闭区间查峰。即使某个启动子不在表达背景中，也影响归属数。
hits = table(out/"summits.tsv", "TF gene gsm peak_row")
inside = defaultdict(list)
n_hits = len(hits)
for tf in sorted({p[0] for p in pairs}):
    for gsm, assay in profiles[tf].items():
        index = defaultdict(list)
        with gzip.open(assay["peak_file"],"rt") as f:
            for number, row in enumerate(csv.reader(f, delimiter="\t"),1):
                left, right, delta = int(row[1])+1, int(row[2]), int(row[9])
                if delta != -1:
                    require(left <= left+delta <= right, gsm)
                    index[row[0].replace("chr","Chr")].append((left+delta,number,left,right))
        for block in index.values():
            block.sort()
        counts = Counter()
        selected = []
        for gene, (chrom, start, end) in bed.items():
            group = index[chrom]
            lo = bisect_left(group, (start+1,))
            hi = bisect_left(group, (end+1,))
            for pos,num,left,right in group[lo:hi]:
                counts[num] += 1
                if (tf,gene) in pairs:
                    selected.append((gene,num,left,right,pos))
        for gene,num,left,right,pos in selected:
            item = tf,gene,gsm,str(num)
            r = hits.pop(item)
            got = [int(r[k]) for k in ("start0","end0","summit0","promoters")]
            require(r["chrom"] == bed[gene][0] and got == [left-1,right,pos-1,counts[num]],item)
            inside[tf,gene,gsm].append((left,right,pos,counts[num]))
require(not hits, "多余峰顶")
print("summits",n_hits,"OK",flush=True)

# 2. 每个信号分段只计落在窗口内的长度。检验覆盖连续性，避免把缺测当成真正的零。
queries = defaultdict(set)
paths = {p.name.split("_")[0]:p for d in ("bigWig","controls") for p in (raw/d).glob("*.bw")}
for tf,gene in pairs:
    for gsm,r in profiles[tf].items():
        for track in [gsm] + r["controls"].split(","):
            queries[track].add(gene)
means = {}
for track, genes in sorted(queries.items()):
    with pyBigWig.open(str(paths[track])) as bw:
        for gene in sorted(genes, key=bed.get):
            chrom, a, b = bed[gene]
            values, last = [], a
            for left,right,x in bw.intervals(chrom,a,b) or ():
                start = max(a,left)
                require(start == last and math.isfinite(x) and x >= 0, (track,gene))
                last = min(b,right)
                values.append((last-start)*x)
            require(last == b, (track,gene,"轨道有缺口"))
            means[track,gene] = math.fsum(values)/(b-a)

# 3. 逐样本复算中位数，再对合格峰作两两比较。分级只看每条关系的最强同一峰对。
samples = table(out/"by_sample.tsv","TF gene gsm")
scores = table(out/"by_gene.tsv","TF gene")
upstream = table(val/"evidence"/run/"graded_edges.tsv","TF target")
require(scores.keys() == pairs.keys(), "候选和背景集合")
n_samples = len(samples)
for tf,gene in pairs:
    qualified = []
    n_top = n_supported = 0
    for gsm,info in profiles[tf].items():
        key = tf,gene,gsm
        row = samples.pop(key)
        exp = means[gsm,gene]
        controls = [means[c,gene] for c in info["controls"].split(",")]
        values = sorted(controls)
        mid = (values[(len(values)-1)//2]+values[len(values)//2])/2
        peaks = inside[key]
        require(row["plate"] == info["plate"] and row["controls"] == info["controls"]
                and int(row["n_peaks"]) == len(peaks),key)
        require([float(v) for v in row["control_means"].split(",")] == controls and
                [float(row[k]) for k in ("mean","median","maximum")] == [exp,mid,values[-1]],key)
        if (tf,gene) in cases:
            saved = prior[key]
            require(float(saved["experiment_mean"]) == exp and saved["controls"] == row["controls"]
                    and list(map(float,saved["control_means"].split(","))) == controls
                    and int(saved["summit"]) == bool(peaks),key)
        if peaks:
            n_top += 1
            if exp > mid:
                n_supported += 1
                qualified.extend((info["plate"],exp > values[-1],*p) for p in peaks)
    strength = 0
    for i, (plate,high,a,b,top,n) in enumerate(qualified):
        for other,strong,l,r,pos,m in qualified[:i]:
            if plate == other or a > r or l > b:
                continue
            specific = a <= pos <= b and l <= top <= r and n+m == 2
            strength = max(strength, 1 + int(specific) + int(specific and strong and high))
    level = ["P4","P3","P2","P1"][strength] if n_supported >= 2 else "NONE"
    result = scores[tf,gene]
    require(int(result["summit_profiles"]) == n_top and int(result["supporting_profiles"]) == n_supported
            and result["grade"] == level, (tf,gene))
    if (tf,gene) in cases:
        require(upstream.get((tf,gene),{}).get("grade","NONE") == level, (tf,gene,"第 46 步"))
require(not samples, "多余的样本行")
print("PASS  47B  scored",len(scores),"candidates",len(cases),"samples",n_samples,"tracks",len(queries))
