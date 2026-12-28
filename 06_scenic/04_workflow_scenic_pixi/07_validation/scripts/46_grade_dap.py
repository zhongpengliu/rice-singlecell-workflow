"""第 46 步。按同一对实验、同一对峰分级。只读第 45 步的峰和同板信号结果。
从项目根目录运行。完成后先看 by_grade.tsv、by_tf.tsv 和 priority.tsv。
"""
import csv
import math
from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path
from statistics import median
from sys import argv, exit

if len(argv) != 3:
    exit("用法：46_grade_dap.py rice 07_validation/evidence/rice")
run, out = argv[1], Path(argv[2])
if out.exists() or out.is_symlink():
    exit(f"{out} 已存在，请复检或换新目录。")
dap = Path("07_validation/dap") / run
signal = Path("07_validation/signal") / run


def read(path):
    with path.open(encoding="utf-8") as f:
        yield from csv.DictReader(f, delimiter="\t")


def write(name, fields, rows):
    with (out / name).open("x", encoding="utf-8", newline="") as f:
        table = csv.writer(f, delimiter="\t", lineterminator="\n")
        table.writerow(fields.split())
        table.writerows(rows)


def key(row):
    return row["TF"], row["target"]


# 1. 核对来自同一批 GSE299004 的候选、实验和同板对照。
assays = defaultdict(dict)
tested = {}
for r in read(dap / "assays.tsv"):
    if r["source"] == "GSE299004":
        tf, gsm = r["TF"], r["sample_id"]
        if not gsm or gsm in assays[tf] or r["plate"] in ("", "NA") or r["controls"] in ("", "NA"):
            exit(f"实验或板号异常 {tf} {gsm}")
        assays[tf][gsm] = r["plate"], r["controls"]
        n = int(r["candidate_edges"])
        if tested.setdefault(tf, n) != n:
            exit(f"同一 TF 的候选数不一致 {tf}")

edges = {}
for r in read(dap / "edges.tsv"):
    if r["source"] != "GSE299004":
        continue
    pair = key(r)
    if pair in edges or pair[0] == pair[1] or pair[0] not in assays:
        exit(f"重复、自身或无实验的候选 {pair}")
    if not 0 <= int(r["start0"]) < int(r["end0"]):
        exit(f"启动子区间异常 {pair}")
    edges[pair] = r

size = Counter(tf for tf, gene in edges)
if any(size[tf] != n for tf, n in tested.items()):
    exit("请核对每个 TF 的候选关系是否完整。")

totals = {}
for r in read(signal / "by_edge.tsv"):
    if key(r) in totals:
        exit(f"信号汇总重复 {key(r)}")
    totals[key(r)] = r
if not edges or edges.keys() != totals.keys():
    exit("峰表和信号表的 TF–靶基因范围不一致。")

# 2. 重新判断峰顶是否位于启动子。一个样本可有多个合格峰，不合并峰顶。
peaks = defaultdict(list)
seen = set()
for r in read(dap / "hits.tsv"):
    pair, gsm = key(r), r["sample_id"]
    if pair not in edges:
        continue
    e = edges[pair]
    number = int(r["peak_row"])
    item = pair, gsm, number
    if item in seen or number < 1 or gsm not in assays[pair[0]] or r["chrom"] != e["chrom"]:
        exit(f"原峰重复或与样本不符 {item}")
    seen.add(item)
    if r["summit0"] == "NA":
        continue
    left, right, top = int(r["start0"]), int(r["end0"]), int(r["summit0"])
    inside = int(e["start0"]) <= top < int(e["end0"])
    if not 0 <= left <= top < right or int(r["summit_inside"]) != inside:
        exit(f"峰顶或区间异常 {item}")
    if inside:
        count = int(r["promoters_at_summit"])
        if count < 1:
            exit(f"峰顶归属数异常 {item}")
        peaks[pair, gsm].append((number, left, right, top, count))

# 3. 按同一个 GSM 复算全启动子均值相对于同板对照的两个严格大于条件。
samples = defaultdict(dict)
for r in read(signal / "by_sample.tsv"):
    pair, gsm = key(r), r["sample_id"]
    plate = r["plate"]
    if (pair not in edges or gsm in samples[pair]
            or assays[pair[0]].get(gsm) != (plate, r["controls"])):
        exit(f"样本、实验板或对照不一致 {pair} {gsm}")
    controls = r["controls"].split(",")
    values = [float(x) for x in r["control_means"].split(",")]
    value = float(r["experiment_mean"])
    if ("" in controls or len(values) != len(controls) or len(set(controls)) != len(values)
            or not all(math.isfinite(x) and x >= 0 for x in values + [value])):
        exit(f"对照数量或信号值异常 {pair} {gsm}")
    mid, high = median(values), max(values)
    flags = [int(r[k]) for k in ("summit", "above_median", "above_max")]
    if (flags != [bool(peaks[pair, gsm]), value > mid, value > high]
            or float(r["control_median"]) != mid or float(r["control_max"]) != high):
        exit(f"信号统计与第 45 步不一致 {pair} {gsm}")
    samples[pair][gsm] = plate, value, mid, high


# 4. 同一对 GSM、同一对原峰须逐级满足条件。各层用集合去重，多个峰不能增加样本数。
sample_fields = "gsm plate peak_row start0 end0 summit0 promoters mean median maximum"
pair_fields = ("TF target pair_grade cross_plate overlap_bp summit_gap_bp reciprocal both_unique both_above_max "
               + " ".join(f"s{i}_{k}" for i in (1, 2) for k in sample_fields.split()))
edge_fields = ("TF target grade reason chrom start0 end0 strand review_sequence importance motif_grade "
               "profiles supporting_profiles supporting_gsms supporting_above_max peak_pairs cross_plate_pairs "
               "overlap_pairs reciprocal_pairs unique_pairs strict_pairs")
pair_rows, graded = [], []
counts = defaultdict(Counter)
for pair, e in sorted(edges.items()):
    tf, gene = pair
    group = samples[pair]
    if group.keys() != assays[tf].keys():
        exit(f"样本不齐 {pair}")
    tops = {gsm for gsm in group if peaks[pair, gsm]}
    above = {gsm for gsm, (_, x, mid, _) in group.items() if x > mid}
    strong = {gsm for gsm, (_, x, _, high) in group.items() if x > high}
    good = sorted(tops & above)
    fields = "profiles summit_profiles above_median_profiles above_max_profiles summit_above_median_profiles"
    reported = [int(totals[pair][k]) for k in fields.split()]
    if (reported != [len(group), len(tops), len(above), len(strong), len(good)]
            or int(e["profiles"]) != len(group) or int(e["summit_profiles"]) != len(tops)
            or totals[pair]["status"] != e["status"] or (e["status"] == "SUMMIT_MULTI") != (len(tops) >= 2)):
        exit(f"请先复检第 45 步的样本数和峰顶数 {pair}")
    counts[tf]["tested"] += 1
    if len(good) < 2:
        continue

    cross, overlap, reciprocal, unique, strict = set(), set(), set(), set(), set()
    before = len(pair_rows)
    for a, b in combinations(good, 2):
        plate_a, x_a, med_a, max_a = group[a]
        plate_b, x_b, med_b, max_b = group[b]
        different = plate_a != plate_b
        high = a in strong and b in strong
        for p, q in product(sorted(peaks[pair, a]), sorted(peaks[pair, b])):
            left, right = max(p[1], q[1]), min(p[2], q[2])
            shared = max(0, right - left)
            mutual = left <= p[3] < right and left <= q[3] < right
            alone = p[4] == q[4] == 1
            grade = "P4"
            if different:
                cross.add((a, b))
                if shared:
                    overlap.add((a, b))
                    grade = "P3"
                if mutual:
                    reciprocal.add((a, b))
                    if alone:
                        unique.add((a, b))
                        grade = "P2"
                        if high:
                            strict.add((a, b))
                            grade = "P1"
            pair_rows.append([tf, gene, grade, int(different), shared, abs(p[3] - q[3]),
                              int(mutual), int(alone), int(high),
                              a, plate_a, *p, x_a, med_a, max_a, b, plate_b, *q, x_b, med_b, max_b])

    # 原因按整条边达到的最深一层给出，不依赖峰表行序。
    if strict:
        tier, reason = "P1", "BOTH_ABOVE_MAX"
    elif unique:
        tier, reason = "P2", "NOT_BOTH_ABOVE_MAX"
    elif reciprocal:
        tier, reason = "P3", "PROMOTER_AMBIGUOUS"
    elif overlap:
        tier, reason = "P3", "SUMMITS_NOT_RECIPROCAL"
    elif cross:
        tier, reason = "P4", "NO_PEAK_OVERLAP"
    else:
        tier, reason = "P4", "SAME_PLATE_ONLY"
    counts[tf][tier] += 1
    graded.append([tf, gene, tier, reason, e["chrom"], e["start0"], e["end0"], e["strand"],
                   int(e["chrom"] in {"ChrUn", "ChrSy"}), e["importance"], e["motif_grade"],
                   len(group), len(good), ",".join(good), len(tops & strong), len(pair_rows) - before,
                   len(cross), len(overlap), len(reciprocal), len(unique), len(strict)])

# 5. 保留所有等级。扩展集包含优先集，两份文件不能相加。
levels = ("P1", "P2", "P3", "P4")
by_grade = []
for level in levels:
    rows = [r for r in graded if r[2] == level]
    by_grade.append([level, len(rows), len({r[0] for r in rows}), len({r[1] for r in rows})])
by_tf = []
for tf, c in sorted(counts.items()):
    values = [c[k] for k in levels]
    plates = {plate for plate, _ in assays[tf].values()}
    by_tf.append([tf, len(assays[tf]), len(plates), c["tested"], sum(values), *values, c["P1"] + c["P2"]])

out.mkdir(parents=True)
write("graded_edges.tsv", edge_fields, graded)
write("priority.tsv", edge_fields, (r for r in graded if r[2] == "P1"))
write("expanded.tsv", edge_fields, (r for r in graded if r[2] in ("P1", "P2")))
write("peak_pairs.tsv", pair_fields, pair_rows)
write("by_grade.tsv", "grade edges TFs targets", by_grade)
write("by_tf.tsv", "TF profiles plates tested eligible P1 P2 P3 P4 expanded", by_tf)
print("DONE  46  eligible", len(graded), "peak pairs", len(pair_rows))
print(out / "by_grade.tsv")
