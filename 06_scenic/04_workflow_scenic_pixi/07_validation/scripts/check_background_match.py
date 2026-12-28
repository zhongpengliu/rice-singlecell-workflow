"""只读复检 47A。用第 08 步基因组、第 29 步 Loom 和第 45 步配对重新核对匹配。
用法 check_background_match.py rice 07_validation/enrichment/rice/match
"""
import csv
import gzip
import math
from collections import Counter, defaultdict
from itertools import groupby
from pathlib import Path
from sys import argv, exit

import h5py
import numpy as np

if len(argv) != 3:
    exit(__doc__)
run, out = argv[1], Path(argv[2])


def require(ok, label):
    if not ok:
        exit(f"FAIL 47A  {label}")


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def numeric(row, field, want):
    if not math.isfinite(want):
        require(row[field] == "NA", field)
    else:
        require(row[field] != "NA" and math.isclose(float(row[field]), want, rel_tol=1e-9, abs_tol=1e-10), field)


# 从基因组正向链计数，方向不影响 GC。重复区间合并；所有启动子都参与重叠判断。
bed = defaultdict(list)
with Path("02_database/promoters/promoters.bed").open() as f:
    for chrom, start, end, gene, score, strand in csv.reader(f, delimiter="\t"):
        bed[chrom].append((int(start), int(end), gene))
repeats = defaultdict(list)
with gzip.open("01_reference/raw/msu7_repeats/osa1_r7.asm.repeat_masked.gff3.gz", "rt") as f:
    for line in f:
        if not line.startswith("#"):
            chrom, _, kind, a, b, *_ = line.split("\t")
            require(kind == "repeat_region", "重复区间类型")
            repeats[chrom].append((int(a)-1, int(b)))

records = read(out / "features.tsv")
features = {r["gene"]: r for r in records}
keep = {r["gene_id"] for r in read(Path("03_expression/gene_filter") / run / "gene_filter.tsv")
        if r["keep"] == "TRUE"}
require(len(records) == len(keep) and set(features) == keep, "匹配全集")
seen = set()
with gzip.open("01_reference/raw/msu7/osa1_r7.asm.fa.gz", "rb") as f:
    blocks = groupby(f, key=lambda line: line.startswith(b">"))
    for is_header, header in blocks:
        require(is_header, "FASTA")
        chrom = next(header)[1:].split()[0].decode()
        dna = b"".join(line.strip() for line in next(blocks)[1]).upper()
        mask = bytearray(len(dna))
        for a, b in repeats[chrom]:
            require(0 <= a < b <= len(dna), "重复序列越界")
            mask[a:b] = b"\x01" * (b-a)
        depth = np.zeros(len(dna)+1, dtype=np.int32)
        for a, b, _ in bed[chrom]:
            depth[a] += 1
            depth[b] -= 1
        np.cumsum(depth, out=depth)
        for a, b, gene in bed[chrom]:
            if gene not in keep:
                continue
            r = features[gene]
            seq = dna[a:b]
            gc = seq.count(b"G") + seq.count(b"C")
            usable = gc + seq.count(b"A") + seq.count(b"T")
            rep = mask.count(1, a, b)
            shared = int(np.count_nonzero(depth[a:b] >= 2))
            require(gene not in seen and r["chrom"] == chrom and usable > 0, gene)
            seen.add(gene)
            require(r["region"] == (chrom if chrom in ("ChrSy", "ChrUn") else "Chr1-12"), gene)
            fields = "start0 end0 usable_bp gc_bp repeat_bp shared_bp".split()
            require([int(r[x]) for x in fields] == [a, b, usable, gc, rep, shared], gene)
            numeric(r, "gc", gc/usable)
            numeric(r, "repeat_frac", rep/(b-a))
            numeric(r, "shared_frac", shared/(b-a))
require(seen == keep, "缺少启动子")

# Loom 按列分块读取，与处理脚本使用的 R 稀疏矩阵分开。
with h5py.File(Path("03_expression/loom") / run / "expression.loom") as h:
    genes = h["row_attrs/Gene"].asstr()[:].tolist()
    x = h["matrix"]
    require(set(genes) == keep and len(genes) == len(keep) == x.shape[0], "Loom 基因")
    detected = np.zeros(len(genes), dtype=int)
    total = np.zeros(len(genes))
    for a in range(0, x.shape[1], 128):
        block = x[:, a:a+128]
        require(np.all(np.isfinite(block)) and np.min(block) >= 0, "Loom 值")
        detected += np.count_nonzero(block, axis=1)
        total += block.sum(axis=1)
    for gene, n, mean in zip(genes, detected, total/x.shape[1]):
        r = features[gene]
        require(int(r["n_detected"]) == n and int(r["n_metacells"]) == x.shape[1], gene)
        numeric(r, "detected", n/x.shape[1])
        numeric(r, "mean_log1p", mean)
        numeric(r, "log2_mean", math.log2(mean))
print("features", len(keep), "OK")

# 从第 45 步恢复候选。逐个用 NumPy 计算距离，独立重放稀缺优先、不放回的贪心匹配。
dap = Path("07_validation/dap") / run
plates = defaultdict(set)
candidates = defaultdict(set)
for r in read(dap / "assays.tsv"):
    if r["source"] == "GSE299004":
        plates[r["TF"]].add(r["plate"])
for r in read(dap / "edges.tsv"):
    tf = r["TF"]
    if r["source"] == "GSE299004" and len(plates[tf]) >= 2:
        candidates[tf].add(r["target"])

def index(name, *fields):
    rows = read(out / (name + ".tsv"))
    tab = {tuple(r[k] for k in fields): r for r in rows}
    require(len(tab) == len(rows), name+" 主键重复")
    return tab


matches = index("matches", "TF", "target", "rank")
coverage = index("coverage", "TF")
balance = index("balance", "TF", "feature")
names = sorted(features)
ix = {g: i for i, g in enumerate(names)}
fields = "gc detected log2_mean repeat_frac shared_frac usable_bp".split()
bounds = np.array([0.05, 0.10, 1., 0.10, 0.15, 125.])
z = np.array([[float(features[g][k]) for k in fields] for g in names])
chrom = np.array([features[g]["chrom"] for g in names])
region = np.array([features[g]["region"] for g in names])
start = np.array([int(features[g]["start0"]) for g in names])
end = np.array([int(features[g]["end0"]) for g in names])
for tf, targets in candidates.items():
    pool = np.array([ix[g] for g in names if g != tf and g not in targets])
    cases = sorted(ix[g] for g in targets)
    potential = {}
    for i in cases:
        delta = np.abs(z[pool] - z[i])
        overlap = (chrom[pool] == chrom[i]) & (start[pool] < end[i]) & (end[pool] > start[i])
        ok = (~overlap) & (region[pool] == region[i]) & (delta <= bounds + 1e-12).all(axis=1)
        scores = np.round(np.sum((delta[ok]/bounds)**2, axis=1), 10)
        potential[i] = sorted(zip(scores, pool[ok]))
    chosen, used = {}, set()
    for i in sorted(cases, key=lambda j: (len(potential[j]), j)):
        choice = [(s, g) for s, g in potential[i] if g not in used][:4]
        chosen[i] = [g for s, g in choice]
        used.update(chosen[i])
        status = "MATCHED" if choice else ("USED_UP" if potential[i] else "NO_MATCH")
        for rank, (score, gene) in enumerate([(0.,i)] + choice):
            r = matches.pop((tf,names[i],str(rank)))
            require(r["gene"] == names[gene] and r["status"] == status and
                    int(r["compatible"]) == len(potential[i]) and int(r["controls"]) == len(choice),
                    f"匹配不符 {tf} {names[i]}")
            numeric(r, "distance2", score)
    kept = [i for i in cases if chosen[i]]
    counts = Counter(len(chosen[i]) for i in cases)
    no_match = sum(not potential[i] for i in cases)
    row = coverage.pop((tf,))
    want = [len(cases),len(pool),len(kept),counts[4],len(used),no_match,counts[0]-no_match]
    cols = "candidates pool matched full controls_used no_match used_up".split()
    require([int(row[k]) for k in cols] == want, tf+" 覆盖统计")

    for j, feature in enumerate(fields):
        r = balance.pop((tf,feature))
        v = z[:,j]
        before, other = v[cases].mean(), v[pool].mean()
        sd = math.sqrt((v[cases].var(ddof=1)+v[pool].var(ddof=1))/2) if min(len(cases),len(pool))>1 else math.nan
        # 常量列的 NumPy 方差可能受浮点舍入影响，零方差时不定义标准化差。
        if min(len(cases),len(pool)) > 1 and np.ptp(v[cases]) == np.ptp(v[pool]) == 0:
            sd = 0.0
        case = np.mean(v[kept]) if kept else math.nan
        control = np.mean([v[chosen[i]].mean() for i in kept]) if kept else math.nan
        gap = max((abs(v[i]-v[g]) for i in kept for g in chosen[i]), default=math.nan)
        for field, value in (("limit",bounds[j]), ("before_case",before), ("pool_mean",other),
                             ("matched_case",case), ("matched_control",control), ("reference_sd",sd),
                             ("smd_before",(before-other)/sd if sd>0 else math.nan),
                             ("smd_after",(case-control)/sd if sd>0 else math.nan), ("max_gap",gap)):
            numeric(r,field,value)
require(candidates and not matches and not coverage and not balance, "多余记录或候选为空")
print("PASS  47A  TF",len(candidates),"candidates",sum(map(len,candidates.values())),"matches and balance OK")
