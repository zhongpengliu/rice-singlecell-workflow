"""49C 固定参考峰，同步平移两个峰顶，核对命中数和可用位置下的期望。先看 summary.tsv。
用法  49_fixed_peak_chance.py rice scan目录 grid目录 07_validation/robustness/rice/chance
"""
import csv
import math
from bisect import bisect_right
from collections import defaultdict
from itertools import product
from pathlib import Path
from sys import argv, exit

if len(argv) != 5:
    exit(__doc__)
run = argv[1]
scan, grid, out = map(Path, argv[2:])
if out.exists() or out.is_symlink():
    exit(f"{out} 已存在，请复检或换目录。")
val = Path("07_validation")
prior = val / "motif_position" / run / "centrality"
limits = ("1e-3", "1e-4", "1e-5")
radii = (25, 50, 100, 200)
rules = ("max", "median")
scopes = ("all", "main")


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


# 1. 按第 18 步所有基因检查峰顶唯一归属。全程固定原始间距和峰内位点。
starts, ends = defaultdict(list), defaultdict(list)
with Path("02_database/promoters/promoters.bed").open() as f:
    for line in f:
        chrom, left, right, *_ = line.split()
        starts[chrom].append(int(left))
        ends[chrom].append(int(right))
for chrom in starts:
    starts[chrom].sort()
    ends[chrom].sort()


def unique(chrom, x):
    return bisect_right(starts[chrom], x) - bisect_right(ends[chrom], x) == 1


sites = defaultdict(list)
for r in read(scan / "sites.tsv"):
    sites[key(r)].append((int(r["start0"]), int(r["end0"]), float(r["p_site"])))
observed = {}
for r in read(grid / "by_edge.tsv"):
    value = r["fixed_bp"]
    observed[key(r), r["rule"], r["p_limit"]] = math.inf if value == "NA" else float(value)
old = {key(r): r for r in read(prior / "anchors.tsv")}

# 2. 左侧峰顶为 x，右侧为 x+gap。每个位点给出一个达标区间，取并集避免重复计数。
rows, groups = [], defaultdict(list)
for r in read(grid / "anchors.tsv"):
    edge, chrom, rule = key(r), r["chrom"], r["rule"]
    left, right, u, v = (int(r[k]) for k in ("left0", "right0", "s1_summit0", "s2_summit0"))
    gap = abs(u-v)
    valid = {x for x in range(left, right-gap) if unique(chrom, x) and unique(chrom, x+gap)}
    if min(u, v) not in valid:
        exit(f"实际峰顶不在可用位置内 {edge}")
    for p in limits:
        distance = observed.pop((edge, rule, p))
        centers = [(a+b-1)/2 for a, b, prob in sites[edge] if left <= a < b <= right and prob <= float(p)]
        for radius in radii:
            close = set()
            for mid in centers:
                close.update(range(math.ceil(mid-radius), math.floor(mid+radius-gap)+1))
            count = len(close & valid)
            hit = int(min(u, v) in close)
            if hit != (distance <= radius):
                exit(f"实际位置与 49B 不符 {edge} {p} {radius}")
            if p == "1e-4" and radius == 50 and (rule == "max") == (r["grade"] == "P1"):
                base = old.pop(edge)
                cols = ("shared_sites", "near50", "valid_positions", "near_positions")
                if [len(centers), hit, len(valid), count] != [int(base[k]) for k in cols]:
                    exit(f"第 48 步参考峰机会数不符 {edge}")
            prob = count/len(valid)
            variable = int(0 < count < len(valid))
            rows.append([*edge, r["grade"], chrom, rule, p, radius, len(centers), hit,
                         len(valid), count, prob, variable])
            for scope in scopes:
                if scope == "main" and chrom in ("ChrUn", "ChrSy"):
                    continue
                groups[rule, scope, p, radius].append((edge[0], int(bool(centers)), hit, prob, variable))
if old or observed or not rows:
    exit("第 48、49 步的参考关系未逐一匹配。")


# 3. 只报告效应大小。设置之间高度重叠，不从多组结果中挑选显著性最强的参数。
def summarize(records):
    shared = sum(has_site for tf, has_site, hit, prob, var in records)
    hits = sum(hit for tf, has_site, hit, prob, var in records)
    expected = math.fsum(prob for tf, has_site, hit, prob, var in records)
    informative = sum(var for tf, has_site, hit, prob, var in records)
    return [len(records), shared, informative, hits, expected, hits/expected if expected else "NA"]


summary, by_tf = [], []
for setting in product(rules, scopes, limits, radii):
    records = groups[setting]
    summary.append([*setting, *summarize(records)])
    for tf in sorted({row[0] for row in records}):
        by_tf.append([*setting, tf, *summarize([row for row in records if row[0] == tf])])

out.mkdir(parents=True)
header = "rule scope p_limit radius_bp "
fields = "eligible shared informative hits expected fold"
write("by_anchor.tsv", "TF target grade chrom rule p_limit radius_bp shared_sites hit valid_positions "
      "near_positions chance informative", rows)
write("summary.tsv", header+fields, summary)
write("by_tf.tsv", header+"TF "+fields, by_tf)
print("DONE  49C  anchor records", len(rows), "settings", len(summary))
print(out / "summary.tsv")
