"""49B 按实际对照条件重选峰对，比较 96 种设置。查看 grid.tsv 和 overlap.tsv。
用法  49_parameter_grid.py rice scan目录 07_validation/robustness/rice/grid
"""
import csv
from collections import Counter, defaultdict
from itertools import product
from math import inf
from pathlib import Path
from sys import argv, exit

if len(argv) != 4:
    exit(__doc__)
run = argv[1]
scan, out = map(Path, argv[2:])
if out.exists() or out.is_symlink():
    exit(f"{out} 已存在，请复检或换目录。")
val = Path("07_validation")
evidence = val / "evidence" / run
prior = val / "motif_position" / run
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


# 1. 只比较有跨板、峰顶相互支持且归属唯一的关系。P3、P4 不因调参晋级。
edges = {key(r): r for r in read(evidence / "graded_edges.tsv") if r["grade"] in ("P1", "P2")}
if not edges:
    exit("没有 P1 或 P2 关系，峰对敏感性比较不适用。")
minimum = defaultdict(lambda: inf)
remaining = {}
for r in read(scan / "scans.tsv"):
    edge = key(r)
    remaining[edge, r["motif_id"]] = int(r["sites_1e3"])
    if int(r["valid_windows"]):
        minimum[edge] = min(minimum[edge], float(r["min_p"]))
sites = defaultdict(list)
for r in read(scan / "sites.tsv"):
    edge = key(r)
    remaining[edge, r["motif_id"]] -= 1
    if edge in edges:
        if r["chrom"] != edges[edge]["chrom"]:
            exit(f"位点染色体不符 {edge}")
        sites[edge].append((int(r["start0"]), int(r["end0"]), float(r["p_site"])))
if any(remaining.values()) or not edges.keys() <= {k for k, mid in remaining}:
    exit("请先复检 49A 的扫描范围及位点数。")

# 2. 中位数模式使用全部满足条件的峰对，包含 P1 关系中原先较低等级的峰对。
pairs = defaultdict(list)
for r in read(evidence / "peak_pairs.tsv"):
    edge = key(r)
    if edge not in edges or r["pair_grade"] not in ("P1", "P2"):
        continue
    e = edges[edge]
    left = max(int(e["start0"]), int(r["s1_start0"]), int(r["s2_start0"]))
    right = min(int(e["end0"]), int(r["s1_end0"]), int(r["s2_end0"]))
    u, v = int(r["s1_summit0"]), int(r["s2_summit0"])
    ids = r["s1_gsm"], int(r["s1_peak_row"]), r["s2_gsm"], int(r["s2_peak_row"])
    if (not left <= min(u, v) <= max(u, v) < right or r["s1_plate"] == r["s2_plate"]
            or ids[0] >= ids[2] or r["both_unique"] != "1"):
        exit(f"第 46 步峰对不符 {edge} {ids}")
    for rule, field in [("max", "maximum"), ("median", "median")]:
        passes = all(float(r[f"s{i}_mean"]) > float(r[f"s{i}_{field}"]) for i in (1, 2))
        if passes != (rule == "median" or r["pair_grade"] == "P1"):
            exit(f"第 46 步信号与等级不符 {edge} {ids}")
        if passes:
            # 参考峰先按间距最小、共同区间最长、GSM 和行号排序，选峰时不读命中情况。
            pairs[edge, rule].append((abs(u-v), left-right, ids, left, right, u, v))


def nearest(edge, pair, limit):
    _, _, _, left, right, u, v = pair
    best = inf
    for a, b, p in sites[edge]:
        if left <= a < b <= right and p <= limit:
            center = (a+b-1)/2
            best = min(best, max(abs(center-u), abs(center-v)))
    return best


# 3. 记录每条边的两种距离。原分级只在这里用于复原 48B、48C 基准。
prior_b = {key(r): r for r in read(prior / "position/by_edge.tsv")}
prior_c = {key(r): r for r in read(prior / "centrality/anchors.tsv")}
if prior_c.keys() != edges.keys():
    exit("第 48 步参考峰清单不符。")
anchors, by_edge, distances = [], [], {}
groups = defaultdict(set)
for edge, e in sorted(edges.items()):
    for rule in rules:
        choices = sorted(pairs[edge, rule])
        if bool(choices) != (rule == "median" or e["grade"] == "P1"):
            exit(f"峰对范围不符 {edge} {rule}")
        if not choices:
            continue
        _, _, ids, left, right, u, v = choices[0]
        label = [*edge, e["grade"], e["chrom"], rule]
        anchors.append([*label, *ids, left, right, u, v])
        groups[rule, "all"].add(edge)
        if e["chrom"] not in ("ChrUn", "ChrSy"):
            groups[rule, "main"].add(edge)
        for p in limits:
            ds = [nearest(edge, pair, float(p)) for pair in choices]
            d, fixed = min(ds), ds[0]
            distances[edge, rule, p] = {"any": d, "fixed": fixed}
            by_edge.append([*label, p, int(minimum[edge] <= float(p)), len(ds),
                            d if d < inf else "NA", fixed if fixed < inf else "NA"])
            if p == "1e-4" and (rule == "max") == (e["grade"] == "P1"):
                b, c = prior_b[edge], prior_c[edge]
                old = inf if b["max_bp"] == "NA" else float(b["max_bp"])
                old_ids = c["s1_gsm"], int(c["s1_peak_row"]), c["s2_gsm"], int(c["s2_peak_row"])
                if d != old or ids != old_ids or int(c["near50"]) != (fixed <= 50):
                    exit(f"无法复原第 48 步 {edge}")

# 4. 每个设置按 TF、靶基因去重。主比较固定为 48B 的 P1，另做相同条件下的阈值比较。
def percent(x, n):
    return 100*x/n if n else "NA"


grid, hits, counts = [], {}, defaultdict(Counter)
for setting in product(rules, ("any", "fixed"), scopes, limits, radii):
    rule, mode, scope, p, radius = setting
    group = groups[rule, scope]
    valid = {k for k in group if minimum[k] <= float(p)}
    found = {k for k in group if distances[k, rule, p][mode] <= radius}
    if not found <= valid:
        exit("不可评估的矩阵出现命中。")
    hits[setting] = found
    grid.append([*setting, len(group), len(valid), len(found),
                 percent(len(found), len(group)), percent(len(found), len(valid))])
    for k in group:
        counts[k]["included"] += 1
        counts[k]["evaluable"] += k in valid
        counts[k]["hits"] += k in found

reference = hits["max", "any", "all", "1e-4", 50]
overlap = []
for setting, found in hits.items():
    same = hits[(*setting[:3], "1e-4", 50)]
    for name, base in [("primary", reference), ("same_group", same)]:
        common, union = len(base & found), len(base | found)
        overlap.append([*setting, name, len(base), len(found), common, len(found-base), len(base-found),
                        union, percent(common, len(base)), common/union if union else "NA"])
stability = []
for k, e in sorted(edges.items()):
    c = counts[k]
    stability.append([*k, e["grade"], e["chrom"], int(k in reference), c["included"], c["evaluable"],
                      c["hits"], percent(c["hits"], c["evaluable"])])

out.mkdir(parents=True)
label = "TF target grade chrom rule "
header = "rule pair_mode scope p_limit radius_bp "
write("anchors.tsv", label+"s1_gsm s1_peak_row s2_gsm s2_peak_row left0 right0 s1_summit0 s2_summit0", anchors)
write("by_edge.tsv", label+"p_limit evaluable pairs any_bp fixed_bp", by_edge)
write("grid.tsv", header+"eligible evaluable hits hit_pct evaluable_pct", grid)
write("overlap.tsv", header+"reference base_hits hits common gained lost union retained_pct jaccard", overlap)
write("stability.tsv", "TF target grade chrom primary_hit included evaluable hits hit_pct_evaluable", stability)
print("DONE  49B  settings", len(grid), "edges", len(edges), "baseline", len(reference))
print(out / "grid.tsv")
