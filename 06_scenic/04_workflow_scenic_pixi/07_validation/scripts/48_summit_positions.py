"""48B 将 48A 的完整位点与第 46 步同一对原峰比较，先看 by_grade.tsv、by_edge.tsv。
用法  48_summit_positions.py rice 07_validation/motif_position/rice/scan 07_validation/motif_position/rice/position
"""
import csv
from collections import Counter, defaultdict
from pathlib import Path
from sys import argv, exit

if len(argv) != 4:
    exit(__doc__)
run, scan, out = argv[1], Path(argv[2]), Path(argv[3])
if out.exists() or out.is_symlink():
    exit(f"{out} 已存在，请复检或换目录。")
evidence = Path("07_validation/evidence") / run
radii = (25, 50, 100)  # 50 bp 为主，另两档只作描述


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


# 1. 每条边保留所有矩阵，包括没有位点的矩阵。核对 48A 的扫描范围和坐标。
edges, expected, observed = {}, {}, Counter()
motifs, usable = Counter(), Counter()
for r in read(evidence / "graded_edges.tsv"):
    edge = key(r)
    if edge in edges:
        exit(f"第 46 步关系重复 {edge}")
    edges[edge] = r
    for item in r["motif_grade"].split(","):
        mid, grade = item.split(":")
        expected[edge, mid] = grade
for r in read(scan / "scans.tsv"):
    edge, mid = key(r), r["motif_id"]
    if expected.pop((edge, mid), None) != r["motif_grade"]:
        exit(f"请核对扫描清单 {edge} {mid}")
    motifs[edge] += 1
    usable[edge] += int(r["attainable"]) == 1 and int(r["valid_windows"]) > 0
    observed[edge, mid] = int(r["sites"])
if not edges or expected:
    exit("48A 扫描清单不完整。")
sites = defaultdict(dict)
for r in read(scan / "sites.tsv"):
    edge, mid = key(r), r["motif_id"]
    e = edges[edge]
    a, b = int(r["start0"]), int(r["end0"])
    if ((mid, a) in sites[edge] or e["chrom"] != r["chrom"]
            or not int(e["start0"]) <= a < b <= int(e["end0"])):
        exit(f"重复或越界位点 {edge} {mid} {a}")
    sites[edge][mid, a] = (mid, a, b, r["strand"])
    observed[edge, mid] -= 1
if any(observed.values()):
    exit("位点数与 48A 清单不符。")

# 2. 原峰逐个保留。在基因组正向计算位点中心减峰顶的距离，偶数长度保留半个碱基。
peaks, inside, peak_rows = {}, {}, []
pairs = defaultdict(dict)
for r in read(evidence / "peak_pairs.tsv"):
    edge = key(r)
    e = edges[edge]
    ids = []
    for prefix in ("s1_", "s2_"):
        gsm, row = r[prefix+"gsm"], int(r[prefix+"peak_row"])
        ident = gsm, row
        ids.append(ident)
        plate = r[prefix+"plate"]
        left, right, top = (int(r[prefix+field]) for field in ("start0", "end0", "summit0"))
        info = (plate, left, right, top)
        if (not left <= top < right or not int(e["start0"]) <= top < int(e["end0"])
                or peaks.setdefault((edge, ident), info) != info):
            exit(f"峰或峰顶不一致 {edge} {ident}")
        if (edge, ident) in inside:
            continue
        hits = inside[edge, ident] = {}
        for loc, site in sites[edge].items():
            mid, a, b, strand = site
            if left <= a and b <= right:
                hits[loc] = (a+b-1)/2 - top
        nearest = ["NA"]*6
        if hits:
            loc = min(hits, key=lambda x: (abs(hits[x]), x))
            nearest = [*sites[edge][loc], hits[loc], abs(hits[loc])]
        peak_rows.append([*edge, e["grade"], gsm, plate, row, e["chrom"], left, right, top, len(hits), *nearest])
    first, second = ids
    cross = peaks[edge, first][0] != peaks[edge, second][0]
    if (first[0] >= second[0] or (first, second) in pairs[edge]
            or cross != int(r["cross_plate"]) or r["pair_grade"] < e["grade"]):
        exit(f"样本或峰对不符 {edge} {ids}")
    pairs[edge][first, second] = r["pair_grade"], cross

# 3. 交集键是同一条边上的同一矩阵和同一起点。保留全部峰对，主统计只认跨板且同等级的对。
pair_rows, shared_rows, edge_rows = [], [], []
groups = defaultdict(list)
for edge, e in sorted(edges.items()):
    grade = e["grade"]
    if len(pairs[edge]) != int(e["peak_pairs"]) or min(g for g, c in pairs[edge].values()) != grade:
        exit(f"第 46 步峰对不全 {edge}")
    eligible, common, best = 0, 0, None
    used = set()
    for (first, second), (tier, cross) in sorted(pairs[edge].items()):
        include = cross and tier == grade
        x, y = inside[edge, first], inside[edge, second]
        shared = sorted(x.keys() & y.keys())
        if include:
            eligible += 1
            used.update([first, second])
            common += bool(shared)
        pair_id = [*edge, *first, *second]
        distances = []
        for loc in shared:
            site = sites[edge][loc]
            d1, d2 = abs(x[loc]), abs(y[loc])
            far = max(d1, d2)
            distances.append(far)
            shared_rows.append([*pair_id, *site, d1, d2, far])
            # 两峰最远距离最小，平局取距离和较小者，最后按位点和样本编号固定顺序。
            rank = (far, d1+d2, site, first, second, d1, d2)
            if include and (best is None or rank < best):
                best = rank
        closest = min(distances, default=float("inf"))
        near = [int(closest <= radius) for radius in radii]
        pair_rows.append([*pair_id, grade, tier, int(cross), int(include), len(shared), *near,
                          closest if shared else "NA"])
    peak_hits = sum(bool(inside[edge, ident]) for ident in used)
    near = [int(best is not None and best[0] <= radius) for radius in radii]
    if not eligible:
        status = "NO_PAIR"
    elif not usable[edge]:
        status = "UNSCANNABLE"
    elif not sites[edge]:
        status = "NO_SITE"
    elif not peak_hits:
        status = "PROMOTER_ONLY"
    elif not common:
        status = "PEAK_ONLY"
    else:
        status = "SHARED_50" if near[1] else "SHARED_FAR"
    witness = ["NA"]*11
    if best is not None:
        far, _, site, first, second, d1, d2 = best
        witness = [*first, *second, *site, d1, d2, far]
    edge_rows.append([*edge, grade, e["chrom"], motifs[edge], usable[edge], len(sites[edge]),
                      len(used), peak_hits, len(pairs[edge]), eligible, common, *near, status, *witness,
                      e["reason"], e["review_sequence"]])
    summary = [1, int(eligible>0), int(usable[edge]>0), int(bool(sites[edge])), int(peak_hits>0), int(common>0), *near]
    for name in [grade, "ALL", edge[0]]:
        groups[name].append(summary)
    if grade in ("P1","P2"):
        groups["P1+P2"].append(summary)


def totals(names):
    for name in names:
        rows = groups[name]
        yield [name, *(map(sum, zip(*rows)) if rows else [0]*9)]


out.mkdir(parents=True)
pair_key = "TF target s1_gsm s1_peak_row s2_gsm s2_peak_row "
site_cols = "motif_id site_start0 site_end0 site_strand "
dist_cols = "d1_bp d2_bp max_bp"
write("by_peak.tsv", "TF target grade gsm plate peak_row chrom start0 end0 summit0 sites "
      + site_cols + "signed_bp distance_bp", peak_rows)
write("shared_sites.tsv", pair_key + site_cols + dist_cols, shared_rows)
write("by_pair.tsv", pair_key + "grade pair_grade cross_plate eligible shared_sites near25 near50 near100 closest_max_bp", pair_rows)
write("by_edge.tsv", "TF target grade chrom motifs scannable promoter_sites peaks peak_hits pairs eligible_pairs "
      "shared_pairs near25 near50 near100 status s1_gsm s1_peak_row s2_gsm s2_peak_row " + site_cols + dist_cols
      + " reason review_sequence", edge_rows)
fields = " edges eligible scannable promoter_hit peak_hit shared near25 near50 near100"
write("by_grade.tsv", "group" + fields, totals(["P1","P2","P3","P4","P1+P2","ALL"]))
write("by_tf.tsv", "TF" + fields, totals(sorted({tf for tf, gene in edges})))
print("DONE  48B  edges", len(edges), "pairs", len(pair_rows), "shared site records", len(shared_rows))
print(out / "by_grade.tsv")
