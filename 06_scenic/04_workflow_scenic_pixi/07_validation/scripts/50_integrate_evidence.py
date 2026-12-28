"""50 以第 42 步非自身关系为全集，整合已复检的 45–49 步。先看 summary.tsv 和 by_tf.tsv。
用法  50_integrate_evidence.py rice 07_validation/integration/rice
"""
import csv
from collections import Counter, defaultdict
from pathlib import Path
from sys import argv, exit

if len(argv) != 3:
    exit(__doc__)
run, out = argv[1], Path(argv[2])
if out.exists() or out.is_symlink():
    exit(f"{out} 已存在，请直接复检或换新目录。")
val = Path("07_validation")
dap = val / "dap" / run
enrich = val / "enrichment" / run / "permute"
position = val / "motif_position" / run
NA = "NA"


def read(path):
    with path.open(encoding="utf-8") as f:
        yield from csv.DictReader(f, delimiter="\t")


def write(name, header, rows):
    with (out / name).open("x", encoding="utf-8", newline="") as f:
        table = csv.writer(f, delimiter="\t", lineterminator="\n")
        table.writerow(header.split())
        table.writerows(rows)


def index(path, expected=None, select=None, by_tf=False):
    records = {}
    for r in read(path):
        if select and r[select[0]] != select[1]:
            continue
        k = r["TF"] if by_tf else (r["TF"], r["target"])
        if k in records or not r["TF"] or (not by_tf and not r["target"]):
            exit(f"缺失或重复主键 {path} {k}")
        records[k] = r
    if expected is not None and records.keys() != expected:
        exit(f"范围不符 {path}，示例 {next(iter(records.keys() ^ expected))}")
    return records


def agree(a, b, fields):
    for field in fields.split():
        if a[field] != b[field]:
            exit(f"请核对同一批次的 {field} {a['TF']} {a['target']}")


# 1. 先核对每一步应有的主键。第 47 步只取 rank=0 的候选，不能把背景基因接入网络。
members = index(Path("06_downstream/importance") / run / "tf_target.tsv")
for (tf, gene), r in members.items():
    if r["is_self"] != str(int(tf == gene)):
        exit(f"第 42 步自身标记不符 {tf} {gene}")
edges = {k for k in members if k[0] != k[1]}
if not edges:
    exit("没有可整合的非自身关系。")
peaks = index(dap / "edges.tsv", edges)
status = defaultdict(set)
for k, row in peaks.items():
    status[row["status"]].add(k)
assayed = edges - status["NO_ASSAY"] - status["OUT_OF_SCOPE"]
primary_study = {k for k in edges if peaks[k]["source"] == "GSE299004"}
signal = index(val / "signal" / run / "by_edge.tsv", primary_study)
plates = defaultdict(set)
for r in read(dap / "assays.tsv"):
    if r["source"] == "GSE299004":
        plates[r["TF"]].add(r["plate"])
cross = {k for k in primary_study if len(plates[k[0]]) >= 2}
match = index(enrich / "pairs.tsv", cross, ("rank", "0"))
matched = {k for k in cross if match[k]["status"] == "MATCHED"}
supported = {k for k in signal if int(signal[k]["summit_above_median_profiles"]) >= 2}
grades = index(val / "evidence" / run / "graded_edges.tsv", supported)
sites = index(position / "position/by_edge.tsv", supported)
expanded = {k for k in grades if grades[k]["grade"] in ("P1", "P2")}
priority = {k for k in grades if grades[k]["grade"] == "P1"}
anchors = index(position / "centrality/anchors.tsv", expanded)
stability = index(val / "robustness" / run / "grid/stability.tsv", expanded)

# 2. 固定原主判据。96/96 与最严门槛无法评估的 64/64 分开，不按命中率混排。
motif_supported = {k for k in priority if sites[k]["near50"] == "1"}
robust, limited = set(), set()
for k, r in stability.items():
    agree(r, grades[k], "grade chrom")
    agree(anchors[k], grades[k], "grade chrom")
    n, valid, hits = (int(r[x]) for x in ("included", "evaluable", "hits"))
    total = 96 if k in priority else 48
    if r["chrom"] in ("ChrSy", "ChrUn"):
        total //= 2
    if (n != total or not 0 <= hits <= valid <= n or r["primary_hit"] != str(int(k in motif_supported))
            or (k in motif_supported and hits == 0)):
        exit(f"第 48、49 步的主名单或分母不符 {k}")
    if k in motif_supported and n == 96 and hits == valid:
        if valid == 96:
            robust.add(k)
        elif valid == 64:
            limited.add(k)

# 3. 两个检验都是 TF 层面的 P1 统计。没有该项检验时保留 NA。
bg = index(enrich / "by_tf.tsv", {t for t, g in cross}, ("endpoint", "P1"), by_tf=True)
central = index(position / "centrality/by_tf.tsv", {t for t, g in priority}, ("group", "P1"), by_tf=True)
tf_fields = "tf_bg_p1_fold tf_bg_p1_q_BH tf_pos_p1_fold tf_pos_p1_q_BH tf_pos_p1_pass"
tf_stats = {}
for tf in {t for t, g in edges}:
    b, c = bg.get(tf, {}), central.get(tf, {})
    q = c.get("q_BH", NA)
    passed = NA if q == NA else int(float(q) <= 0.05)
    tf_stats[tf] = [b.get("fold_background", NA), b.get("q_BH", NA), c.get("fold", NA), q, passed]

# 4. 按 TF、target 连接。仅在该层确实不适用时填 NA，保留观测到的 0。
network_cols = "regulon weight importance in_gmt motif_grade"
peak_cols = "source chrom start0 end0 strand profiles overlap_profiles summit_profiles shared_region unique_summit"
signal_cols = "above_median_profiles above_max_profiles summit_above_median_profiles"
grade_cols = "grade reason supporting_gsms supporting_above_max"
site_cols = ("near50 max_bp motif_id site_start0 site_end0 site_strand "
             "s1_gsm s1_peak_row s2_gsm s2_peak_row d1_bp d2_bp")
header = " ".join(["TF target", network_cols, peak_cols, "dap_status review_sequence", signal_cols,
                   grade_cols, "match_status controls position_status", site_cols, "fixed_near50",
                   "included evaluable hits primary_hit stability_flag", tf_fields])


def values(r, fields):
    return [r[x] if r else NA for x in fields.split()]


rows, sources = {}, {}
for k in sorted(edges):
    tf, gene = k
    m, d, s = members[k], peaks[k], signal.get(k)
    e, b, p = grades.get(k), match.get(k), sites.get(k)
    a, r = anchors.get(k), stability.get(k)
    agree(m, d, "importance motif_grade")
    if (sources.setdefault(tf, d["source"]) != d["source"]
            or (d["source"] == NA) != (d["status"] == "NO_ASSAY")):
        exit(f"第 45 步实验来源不一致 {k}")
    review = int(d["chrom"] in ("ChrSy", "ChrUn"))
    if s:
        agree(s, d, "profiles summit_profiles status")
    if e:
        agree(e, d, "chrom start0 end0 strand profiles importance motif_grade")
        agree(e, p, "grade reason chrom review_sequence")
        if (e["grade"] not in ("P1", "P2", "P3", "P4") or int(e["review_sequence"]) != review
                or e["supporting_profiles"] != s["summit_above_median_profiles"]):
            exit(f"第 46 步分级或样本数不符 {k}")
        near = p["max_bp"] != NA and float(p["max_bp"]) <= 50
        if int(p["near50"]) != near or (p["status"] == "SHARED_50") != near:
            exit(f"第 48 步位置不符 {k}")
    if b:
        if (b["gene"] != gene or b["grade"] != (e["grade"] if e else "NONE")
                or b["status"] not in ("MATCHED", "NO_MATCH", "USED_UP")
                or (k in matched) != (int(b["controls"]) > 0)):
            exit(f"第 47 步匹配或等级不符 {k}")
    flag = "OTHER" if r else NA
    if k in robust:
        flag = "ALL_96"
    elif k in limited:
        flag = "LIMITED_64"
    rows[k] = [tf, gene, *values(m, network_cols), *values(d, peak_cols), d["status"], review,
               *values(s, signal_cols), *values(e, grade_cols), *values(b, "status controls"),
               *values(p, "status " + site_cols), *values(a, "near50"),
               *values(r, "included evaluable hits primary_hit"), flag, *tf_stats[tf]]

# 5. 各名单均从同一张总表按键提取。汇总中的分组有重叠，不能把各行相加。
sets = dict(all=edges, assayed=assayed, supported=supported, expanded=expanded, priority=priority,
            motif_supported=motif_supported, robust=robust, limited=limited)
counts = dict(all=edges, no_assay=status["NO_ASSAY"], out_of_scope=status["OUT_OF_SCOPE"], assayed=assayed)
outcomes = ("NO_OVERLAP", "INTERVAL_ONLY", "SUMMIT_ONE", "SUMMIT_MULTI", "COLD_OVERLAP")
if not status.keys() <= {"NO_ASSAY", "OUT_OF_SCOPE", *outcomes}:
    exit("请核对第 45 步的实验状态。")
for name in outcomes:
    counts[name.lower()] = status[name]
counts.update(cross_plate=cross, matched=matched, unmatched=cross-matched)
counts.update(sets)
summary = [[name, len(group), len({t for t, g in group}), len({g for t, g in group})]
           for name, group in counts.items()]
per_tf = [Counter(t for t, g in group) for group in counts.values()]
tf_rows = [[t, sources[t], *(c[t] for c in per_tf), *tf_stats[t]] for t in sorted(sources)]

out.mkdir(parents=True)
for name, group in sets.items():
    write(name + "_edges.tsv", header, (rows[k] for k in sorted(group)))
write("by_tf.tsv", "TF source " + " ".join(counts) + " " + tf_fields, tf_rows)
write("summary.tsv", "set edges TFs targets", summary)
print("DONE  50  TFs", len(tf_rows), "edges", len(edges), "robust", len(robust), "limited", len(limited))
print(out / "summary.tsv", out / "robust_edges.tsv")
