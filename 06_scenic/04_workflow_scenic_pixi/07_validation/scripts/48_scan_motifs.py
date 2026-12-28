"""48A 只扫描第 46 步每条关系在第 34 步实际对应的 motif。先看 matrices.tsv 和 scans.tsv。
用法  48_scan_motifs.py rice 07_validation/motif_position/rice/scan
"""
import csv
from collections import Counter
from pathlib import Path
from sys import argv, exit

import numpy as np

if len(argv) != 3:
    exit(__doc__)
run, out = argv[1], Path(argv[2])
if out.exists() or out.is_symlink():
    exit(f"{out} 已存在，请复检或换目录。")
db = Path("02_database")
prom = db / "promoters"
selection = db / "motif_selection"
alpha = 0.0001  # 单一窗口、单一方向的名义上尾概率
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


# 1. 按边取矩阵，核对原网络、入选关系和正式注释。不能拿同一 TF 的其他矩阵补位。
members = {}
for r in read(Path("04_network/regulons") / run / "members.tsv"):
    if key(r) in members:
        exit(f"网络成员重复 {key(r)}")
    members[key(r)] = r["motif_grade"]
grades = {(r["gene_id"], r["motif_id"]): r["grade"] for r in read(selection / "selected_pairs.tsv")}
annotations = {(r["gene_name"], r["#motif_id"]): r["description"].split()[0]
               for r in read(db / "cistarget_filtered/motif_annotations.tbl")}
coords, tasks = {}, {}
for r in read(Path("07_validation/evidence") / run / "graded_edges.tsv"):
    tf, gene = edge = key(r)
    if tf == gene or members.get(edge) != r["motif_grade"] or not r["motif_grade"]:
        exit(f"请核对第 34、46 步的关系 {edge}")
    region = r["chrom"], int(r["start0"]), int(r["end0"]), r["strand"]
    if coords.setdefault(gene, region) != region:
        exit(f"同一基因的坐标不一致 {gene}")
    for item in r["motif_grade"].split(","):
        mid, grade = item.split(":")
        if (grade not in ("A", "B", "C") or grades.get((tf, mid)) != grade
                or annotations.get((tf, mid)) != "grade=" + grade or (tf, gene, mid) in tasks):
            exit(f"矩阵配对重复或与正式库不符 {edge} {item}")
        tasks[tf, gene, mid] = grade
if not tasks:
    exit("没有需要扫描的关系。")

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


# 3. 保存实际可达到的分数门槛。达不到阈值也保留该矩阵及其扫描记录。
needed = {mid for tf, gene, mid in tasks}
header, *blocks = (selection / "selected.meme").read_text().split("MOTIF ")
if header != "MEME version 4\n\nALPHABET= ACGT\n\nstrands: + -\n\n":
    exit("请核对第 20 步 MEME 表头。")
models, matrices = {}, []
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
    info = ["UNATTAINABLE", "NA", "NA"] if cutoff is None else ["OK", cutoff, tail[cutoff - low]]
    matrices.append([mid, len(rows), at, gc, bg[0], bg[1], tail[-1], *info])
if models.keys() != needed:
    exit("请检查第 20 步是否缺少矩阵。")


def scan(seq, weights, size):
    total = np.zeros(size)
    for i, row in enumerate(weights):
        total += row[seq[i:i + size]]
    return total


# 4. 同一矩阵同一区间双向达标只记一次，保留高分方向，平分标为 both。
scans, sites = [], []
for (tf, gene, mid), grade in sorted(tasks.items()):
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
    scans.append([tf, gene, mid, grade, size, valid.sum(), int(cutoff is not None), len(sites)-before])

out.mkdir(parents=True)
write("matrices.tsv", "motif_id width AT GC bg_A bg_C min_p status cutoff_int cutoff_p", matrices)
write("scans.tsv", "TF target motif_id motif_grade windows valid_windows attainable sites", scans)
write("sites.tsv", "TF target motif_id chrom start0 end0 strand score_int p_site", sites)
print("DONE  48A  motifs", len(models), "scans", len(scans), "sites", len(sites))
print(out / "scans.tsv")
