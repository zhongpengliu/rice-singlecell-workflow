"""48C 在 P1 及 P1+P2 内检验位置集中。每条关系先选一对参考峰。看 summary.tsv 和 by_tf.tsv。
用法  48_test_centrality.py rice 07_validation/motif_position/rice/position 07_validation/motif_position/rice/centrality
"""
import csv
import math
from bisect import bisect_right
from collections import defaultdict, namedtuple
from pathlib import Path
from sys import argv, exit

if len(argv) != 4:
    exit(__doc__)
run, position, out = argv[1], Path(argv[2]), Path(argv[3])
if out.exists() or out.is_symlink():
    exit(f"{out} 已存在，请复检或换目录。")
evidence = Path("07_validation/evidence") / run
radius = 50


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


# 1. 先选参考峰，不看 motif。优先两峰顶最近，再取启动子内共同区间最长者。
def pair_id(r):
    return (key(r), r["s1_gsm"], int(r["s1_peak_row"]), r["s2_gsm"], int(r["s2_peak_row"]))


edges = {key(r): r for r in read(evidence / "graded_edges.tsv") if r["grade"] in ("P1", "P2")}
anchor = {}
for r in read(evidence / "peak_pairs.tsv"):
    edge = key(r)
    if edge not in edges or r["pair_grade"] != edges[edge]["grade"]:
        continue
    e = edges[edge]
    left = max(int(e["start0"]), int(r["s1_start0"]), int(r["s2_start0"]))
    right = min(int(e["end0"]), int(r["s1_end0"]), int(r["s2_end0"]))
    s1, s2 = int(r["s1_summit0"]), int(r["s2_summit0"])
    if (not left <= min(s1, s2) <= max(s1, s2) < right or r["cross_plate"] != "1"
            or r["both_unique"] != "1" or r["reciprocal"] != "1"):
        exit(f"参考峰条件不符 {edge}")
    rank = (abs(s1-s2), left-right, pair_id(r), left, right, s1, s2)
    if edge not in anchor or rank < anchor[edge]:
        anchor[edge] = rank
if not edges:
    exit("没有 P1 或 P2 关系，48C 不适用。")
if edges.keys() != anchor.keys():
    exit("部分 P1 或 P2 关系缺少参考峰。")

# 2. 固定共同区间内所有合格位点。峰顶同步移动时，仍须唯一归属该启动子。
starts, ends = defaultdict(list), defaultdict(list)
with Path("02_database/promoters/promoters.bed").open() as bed:
    for line in bed:
        chrom, a, b, *_ = line.split()
        starts[chrom].append(int(a))
        ends[chrom].append(int(b))
for chrom in starts:
    starts[chrom].sort()
    ends[chrom].sort()


def unique(chrom, x):
    return bisect_right(starts[chrom], x) - bisect_right(ends[chrom], x) == 1


reported = {pair_id(r): (int(r["shared_sites"]), int(r["near50"])) for r in read(position / "by_pair.tsv")}
centers = defaultdict(list)
for r in read(position / "shared_sites.tsv"):
    centers[pair_id(r)].append((int(r["site_start0"]) + int(r["site_end0"]) - 1) / 2)

Anchor = namedtuple("Anchor", "TF target grade s1_gsm s1_peak_row s2_gsm s2_peak_row chrom left0 right0 "
                    "s1_summit0 s2_summit0 gap_bp shared_sites near50 valid_positions near_positions chance informative")
rows = []
for edge, e in sorted(edges.items()):
    gap, _, ident, left, right, s1, s2 = anchor[edge]
    chrom = e["chrom"]
    # x 是偏左的峰顶，另一个是 x+gap。对多个 motif 的达标范围取并集，一条边只计一次。
    positions = {x for x in range(left, right-gap) if unique(chrom, x) and unique(chrom, x+gap)}
    passed = set()
    for mid in centers[ident]:
        passed.update(range(math.ceil(mid-radius), math.floor(mid+radius-gap)+1))
    hits = positions & passed
    actual = min(s1, s2)
    near = int(actual in hits)
    n = len(centers[ident])
    if actual not in positions or reported[ident] != (n, near):
        exit(f"峰顶归属或 48B 共同位点不一致 {ident}")
    rows.append(Anchor(*edge, e["grade"], *ident[1:], chrom, left, right, s1, s2, gap, n, near,
                       len(positions), len(hits), len(hits)/len(positions), int(0 < len(hits) < len(positions))))


# 3. 每个 TF 内假设各边的参考峰顶位置独立均匀，用泊松二项分布计算单侧上尾。
def upper_tail(probabilities, actual):
    mass = [1.0]
    for p in probabilities:
        temp = [0.0] * (len(mass)+1)
        for j, value in enumerate(mass):
            temp[j] += (1-p)*value
            temp[j+1] += p*value
        mass = temp
    return min(1.0, math.fsum(mass[actual:]))


def summarize(group, subset, tf=None):
    probs = [r.chance for r in subset]
    expected = math.fsum(probs)
    actual = sum(r.near50 for r in subset)
    informative = sum(r.informative for r in subset)
    fields = [len(subset), sum(r.shared_sites>0 for r in subset), informative, actual, expected,
              actual/expected if expected else "NA"]
    if tf is None:
        return [group, *fields]
    p = upper_tail(probs, actual) if informative else "NA"
    return [group, tf, *fields, p, "NA"]


summary, by_tf = [], []
for group in ("P1", "P1+P2"):
    subset = [r for r in rows if group == "P1+P2" or r.grade == "P1"]
    summary.append(summarize(group, subset))
    for tf in sorted({r.TF for r in subset}):
        by_tf.append(summarize(group, [r for r in subset if r.TF == tf], tf))
# 两套名单的可检验 TF 一起做 BH 校正。名单重叠，不计算跨 TF 的合并 P 值。
tests = sorted((r for r in by_tf if r[-2] != "NA"), key=lambda r: r[-2])
q = 1.0
for i in range(len(tests), 0, -1):
    q = min(q, tests[i-1][-2]*len(tests)/i)
    tests[i-1][-1] = q

out.mkdir(parents=True)
write("anchors.tsv", " ".join(Anchor._fields), rows)
fields = " edges shared informative near50 expected fold"
write("summary.tsv", "group"+fields, summary)
write("by_tf.tsv", "group TF"+fields+" p_upper q_BH", by_tf)
print("DONE  48C  anchors", len(rows), "tests", len(tests), "BH <= 0.05", sum(r[-1]<=0.05 for r in tests))
print(out / "summary.tsv")
