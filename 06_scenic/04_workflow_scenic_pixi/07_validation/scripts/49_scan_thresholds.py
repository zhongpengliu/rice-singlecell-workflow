"""49A 固定第 48 步的序列、矩阵和背景，补扫至 1e-3。查看 by_threshold.tsv。
用法  49_scan_thresholds.py rice 07_validation/robustness/rice/scan
"""
import csv
from collections import Counter, namedtuple
from pathlib import Path
from sys import argv, exit

import numpy as np

if len(argv) != 3:
    exit(__doc__)
run, out = argv[1], Path(argv[2])
if out.exists() or out.is_symlink():
    exit(f"{out} 已存在，请复检或换目录。")
prior = Path("07_validation/motif_position") / run / "scan"
db = Path("02_database")
prom = db / "promoters"
selection = db / "motif_selection"
limits = (1e-3, 1e-4, 1e-5)
alpha = max(limits)
letters = "ACGT"


def read(path):
    with path.open() as f:
        yield from csv.DictReader(f, delimiter="\t")


def write(name, fields, rows):
    with (out / name).open("x", newline="") as f:
        table = csv.writer(f, delimiter="\t", lineterminator="\n")
        table.writerow(fields.split())
        table.writerows(rows)


def key(r):
    return r["TF"], r["target"]


# 1. 同一条边只扫描原先指定的矩阵。三档共用一次扫描。
tasks = {}
for r in read(prior / "scans.tsv"):
    task = (r["TF"], r["target"], r["motif_id"])
    if task in tasks:
        exit(f"第 48 步扫描清单重复 {task}")
    tasks[task] = r
coords, expected = {}, {}
for r in read(Path("07_validation/evidence") / run / "graded_edges.tsv"):
    tf, gene = key(r)
    coords[gene] = r["chrom"], int(r["start0"]), int(r["end0"]), r["strand"]
    for item in r["motif_grade"].split(","):
        mid, grade = item.split(":")
        expected[tf, gene, mid] = grade
if not tasks or {k: v["motif_grade"] for k, v in tasks.items()} != expected:
    exit("第 46、48 步的边或矩阵不一致。")

# 2. 全部启动子估计链对称背景。只把目标基因序列转回参考基因组正向。
counts, dna = Counter(), {}
lookup = np.full(256, 4, dtype=int)
lookup[list(b"ACGT")] = range(4)
records = (prom / "promoters.fa").read_text().split(">")[1:]
with (prom / "promoters.bed").open() as bed:
    for line, record in zip(bed, records, strict=True):
        chrom, left, right, gene, _, strand = line.split()
        name, *lines = record.splitlines()
        seq = "".join(lines).upper()
        if name != gene or len(seq) != int(right) - int(left) or strand not in ("+", "-"):
            exit(f"启动子与 BED 不符 {gene}")
        for base in letters:
            counts[base] += seq.count(base)
        if gene in coords:
            if coords[gene] != (chrom, int(left), int(right), strand) or gene in dna:
                exit(f"启动子重复或与第 46 步坐标不符 {gene}")
            if strand == "-":
                seq = seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]
            dna[gene] = lookup[np.frombuffer(seq.encode("ascii"), dtype=np.uint8)]
if coords.keys() != dna.keys() or min(counts.values()) <= 0:
    exit("缺启动子或背景碱基。")
at, gc = counts["A"] + counts["T"], counts["C"] + counts["G"]
bg = np.array([at, gc, gc, at]) / (2 * (at + gc))


def calibrate(ppm):
    # 每个碱基的分值取整到 0.01 bit。概率 0 的分支不参与有限分数的分布，不重新归一。
    scores = np.full((len(ppm), 5), -np.inf)  # 零概率或未知碱基不能成为命中
    mass, low = np.array([1.0]), 0
    for row, p in zip(scores, ppm):
        bases = np.flatnonzero(p > 0)
        points = np.rint(100 * np.log2(p[bases] / bg[bases])).astype(int)
        row[bases] = points
        smallest = min(points)
        low += smallest
        shifted = np.zeros(len(mass) + max(points) - smallest)
        for b, offset in zip(bases, points - smallest):
            shifted[offset:offset + len(mass)] += bg[b] * mass
        mass = shifted
    tail = mass[::-1].cumsum()[::-1]
    passing = np.flatnonzero((mass > 0) & (tail <= alpha))
    cutoff = low + passing[0] if len(passing) else None
    return scores, low, tail, cutoff


# 3. 沿用第 48 步的离散评分，只改变过线门槛。
needed = {mid for tf, gene, mid in tasks}
header, *blocks = (selection / "selected.meme").read_text().split("MOTIF ")
if header != "MEME version 4\n\nALPHABET= ACGT\n\nstrands: + -\n\n":
    exit("请核对第 20 步 MEME 表头。")
models = {}
for block in blocks:
    mid, params, *rows = block.rstrip().splitlines()
    if mid not in needed:
        continue
    ppm = np.array([line.split() for line in rows], dtype=float)
    if (not rows or ppm.shape != (len(rows), 4) or mid in models or np.any(ppm < 0)
            or params != f"letter-probability matrix: alength= 4 w= {len(rows)}"
            or not np.allclose(ppm.sum(axis=1), 1, rtol=0, atol=1e-12)):
        exit(f"矩阵格式或概率异常 {mid}")
    scores, low, tail, cutoff = models[mid] = calibrate(ppm)
if models.keys() != needed:
    exit("请检查第 20 步是否缺少矩阵。")


def scan(seq, weights, size):
    total = np.zeros(size)
    for i, row in enumerate(weights):
        total += row[seq[i:i + size]]
    return total


# 4. 同一矩阵同一区间双向达标只记一次，保留高分方向，平分标为 both。
Scan = namedtuple('Scan','tf gene motif grade windows valid min_p counts')
scans, sites = [], []
for (tf, gene, mid), prior_row in sorted(tasks.items()):
    scores, low, tail, cutoff = models[mid]
    seq, width = dna[gene], len(scores)
    size = max(0, len(seq) - width + 1)
    bad = np.r_[0, np.cumsum(seq == 4)]
    valid = bad[width:] == bad[:size]
    chrom, left, _, _ = coords[gene]
    before = len(sites)
    if cutoff is not None and size:
        plus = scan(seq, scores, size)
        minus = scan(seq, scores[::-1, [3, 2, 1, 0, 4]], size)
        best = np.maximum(plus, minus)
        for j in np.flatnonzero(valid & (best >= cutoff)):
            strand = "both" if plus[j] == minus[j] else "+" if plus[j] > minus[j] else "-"
            score = int(best[j])
            sites.append([tf, gene, mid, chrom, left+j, left+j+width, strand, score, tail[score-low]])
    n = [sum(site[-1] <= p for site in sites[before:]) for p in limits]
    if [size, valid.sum(), n[1]] != [int(prior_row[k]) for k in ("windows", "valid_windows", "sites")]:
        exit(f"原门槛扫描数与 48A 不符 {tf} {gene} {mid}")
    scans.append(Scan(tf, gene, mid, prior_row["motif_grade"], size, valid.sum(), tail[-1], n))

# 5. 复原 48A 的每一条记录，防止仅总数相同。对同一矩阵按起点和方向定位。
ref = Counter((r["TF"], r["target"], r["motif_id"], r["chrom"], int(r["start0"]), int(r["end0"]),
               r["strand"], int(r["score_int"]), float(r["p_site"])) for r in read(prior / "sites.tsv"))
if Counter(tuple(s) for s in sites if s[-1] <= 1e-4) != ref:
    exit("原门槛的位点与第 48 步不符，请先复检 48A。")

summary = []
for i, limit in enumerate(limits):
    evaluable = {(row.tf, row.gene) for row in scans if row.valid and row.min_p <= limit}
    hit = [row for row in scans if row.counts[i]]
    possible = sum(tail[-1] <= limit for _, _, tail, _ in models.values())
    summary.append([f"1e-{i+3}", possible, len(evaluable), len(hit),
                    len({(r.tf, r.gene) for r in hit}), sum(r.counts[i] for r in hit)])

out.mkdir(parents=True)
write("sites.tsv", "TF target motif_id chrom start0 end0 strand score_int p_site", sites)
write("scans.tsv", "TF target motif_id motif_grade windows valid_windows min_p sites_1e3 sites_1e4 sites_1e5",
      ([*r[:-1], *r.counts] for r in scans))
write("by_threshold.tsv", "p_limit attainable_motifs evaluable_edges hit_scans edges_with_site sites", summary)
print("DONE  49A  scans", len(scans), "sites", len(sites), "48A reproduced", sum(ref.values()))
print(out / "by_threshold.tsv")
