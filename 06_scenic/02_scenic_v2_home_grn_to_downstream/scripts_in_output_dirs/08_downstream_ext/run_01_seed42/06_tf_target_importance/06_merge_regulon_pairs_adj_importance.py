#!/usr/bin/env python3
"""
Imitate 01_GZ_GRN_Max_第三版/SC00_GRN (R/IO.R::LoadpySCENICOutput, scripts/05_tf_modules.R):
  1. regulon GMT -> strip "(Ng)" suffix -> TF, target; id = TF-target
  2. GRNBoost adjacency (TF, target, importance); id = TF-target
  3. keep adjacency edges whose id is in the regulon ids
  4. left_join(adj, tf2target, by = c("id","TF","target"))

Rice adaptation (this script):
  - Main regulon table = ALL motif-supported TF-target pairs (07_downstream/02_summary/.../04_regulon_TF_target_pairs.tsv,
    133 regulons, regulon named "TF(+)"), not the GMT (export_min_targets=10, 103 regulons).
  - Output keeps every motif-supported pair (left side = pairs), with found_in_adj / importance
    so that pairs missing from the adjacency table are visible instead of dropped.
  - Extra column in_gmt_min10 marks whether the TF-target pair appears in the >=10 GMT.
  - NO importance cutoff (no importance >= 1), NO min-regulon filter, NO TF-TF network / clustering,
    NO Pearson/Spearman correlation.
Stdlib only.
"""
import csv, hashlib, os, re, statistics, sys, datetime

BASE = "/public/home/liuzhongpeng/scenic_v2_home"
PAIRS = f"{BASE}/07_downstream/02_summary/run_01_seed42/04_regulon_TF_target_pairs.tsv"
ADJ = f"{BASE}/04_grn/01_adjacencies_run01/run_01_seed42/adjacencies.tsv"
GMT = f"{BASE}/07_downstream/01_regulon_export/run_01_seed42/02_ctx.regulons.gmt"
OUT = sys.argv[1]

def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()

# ---- 1. all motif-supported regulon pairs ----
pairs = []
with open(PAIRS) as f:
    r = csv.DictReader(f, delimiter="\t")
    assert r.fieldnames == ["regulon", "TF", "target_gene"], r.fieldnames
    for row in r:
        reg = row["regulon"]
        tf_from_reg = re.sub(r"\([+-]\)$", "", reg)
        pairs.append((reg, row["TF"], row["target_gene"], tf_from_reg == row["TF"]))
pair_ids = {f'{tf}-{tg}' for _, tf, tg, _ in pairs}

# ---- GMT (min 10 targets) ----
gmt_ids, gmt_tfs = set(), set()
with open(GMT) as f:
    for line in f:
        x = line.rstrip("\n").rstrip("\r").split("\t")
        if not x or not x[0]:
            continue
        tf = re.sub(r"\(\d+g\)$", "", x[0])
        gmt_tfs.add(tf)
        for t in x[2:]:
            if t:
                gmt_ids.add(f"{tf}-{t}")

# ---- 2/3. stream adjacency, keep edges in regulon ids ----
adj = {}
adj_dup = 0
n_adj_rows = 0
with open(ADJ) as f:
    header = f.readline().rstrip("\n").split("\t")
    assert header[:3] == ["TF", "target", "importance"], header
    for line in f:
        n_adj_rows += 1
        tf, tg, imp = line.rstrip("\n").split("\t")[:3]
        pid = f"{tf}-{tg}"
        if pid in pair_ids:
            if pid in adj:
                adj_dup += 1
            adj[pid] = imp

# ---- 4. merge: left = all motif-supported pairs ----
merged_path = os.path.join(OUT, "06_regulon_TF_target_importance.tsv")
rows = []
for reg, tf, tg, ok in pairs:
    pid = f"{tf}-{tg}"
    imp = adj.get(pid, "")
    rows.append({
        "regulon": reg, "TF": tf, "target": tg,
        "importance": imp,
        "found_in_adj": "TRUE" if pid in adj else "FALSE",
        "in_gmt_min10": "TRUE" if pid in gmt_ids else "FALSE",
        "id": pid,
    })
cols = ["regulon", "TF", "target", "importance", "found_in_adj", "in_gmt_min10", "id"]
with open(merged_path, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

# ---- distribution summaries (no cutoff) ----
def q(vals, p):
    if not vals:
        return ""
    s = sorted(vals)
    if len(s) == 1:
        return s[0]
    k = (len(s) - 1) * p
    lo = int(k); hi = min(lo + 1, len(s) - 1)
    return s[lo] + (s[hi] - s[lo]) * (k - lo)

def summarize(label, subset):
    vals = [float(r["importance"]) for r in subset if r["found_in_adj"] == "TRUE"]
    miss = sum(1 for r in subset if r["found_in_adj"] == "FALSE")
    tfs = {r["TF"] for r in subset}
    d = {"subset": label, "n_pairs": len(subset), "n_regulon_TF": len(tfs),
         "n_with_importance": len(vals), "n_missing_importance": miss}
    if vals:
        d.update({"min": min(vals), "q01": q(vals, .01), "q05": q(vals, .05), "q25": q(vals, .25),
                  "median": statistics.median(vals), "mean": (sum(vals)/len(vals)), "q75": q(vals, .75),
                  "q95": q(vals, .95), "q99": q(vals, .99), "max": max(vals),
                  "n_importance_ge_1": sum(v >= 1 for v in vals)})
    return d

summ = [summarize("all_motif_supported_pairs", rows),
        summarize("in_gmt_min10", [r for r in rows if r["in_gmt_min10"] == "TRUE"]),
        summarize("not_in_gmt_min10", [r for r in rows if r["in_gmt_min10"] == "FALSE"])]
scols = ["subset", "n_pairs", "n_regulon_TF", "n_with_importance", "n_missing_importance", "min", "q01", "q05",
         "q25", "median", "mean", "q75", "q95", "q99", "max", "n_importance_ge_1"]
with open(os.path.join(OUT, "06_importance_distribution_summary.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=scols, delimiter="\t", lineterminator="\n", restval="")
    w.writeheader()
    for d in summ:
        w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in d.items()})

# per-regulon counts
per = {}
for r in rows:
    d = per.setdefault(r["TF"], {"regulon": r["regulon"], "TF": r["TF"], "n_targets": 0, "n_with_importance": 0,
                                 "in_gmt_min10": "FALSE", "imps": []})
    d["n_targets"] += 1
    if r["found_in_adj"] == "TRUE":
        d["n_with_importance"] += 1
        d["imps"].append(float(r["importance"]))
    if r["in_gmt_min10"] == "TRUE":
        d["in_gmt_min10"] = "TRUE"
with open(os.path.join(OUT, "06_per_regulon_summary.tsv"), "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["regulon", "TF", "n_targets", "n_with_importance", "n_missing_importance", "in_gmt_min10",
                "importance_min", "importance_median", "importance_max"])
    for tf in sorted(per):
        d = per[tf]
        im = d["imps"]
        w.writerow([d["regulon"], tf, d["n_targets"], d["n_with_importance"], d["n_targets"] - d["n_with_importance"],
                    d["in_gmt_min10"], f"{min(im):.6g}" if im else "", f"{statistics.median(im):.6g}" if im else "",
                    f"{max(im):.6g}" if im else ""])

# ---- run_info ----
pair_tfs = {tf for _, tf, _, _ in pairs}
n_found = sum(r["found_in_adj"] == "TRUE" for r in rows)
n_gmt = sum(r["in_gmt_min10"] == "TRUE" for r in rows)
info = [
    ("run_time", datetime.datetime.now().astimezone().isoformat(timespec="seconds")),
    ("host", os.uname().nodename),
    ("method", "reference 01_GZ_GRN_Max_第三版/SC00_GRN LoadpySCENICOutput / 05_tf_modules.R: id=TF-target; keep motif-supported regulon TF-target pairs; attach GRNBoost2 importance"),
    ("pairs_file", PAIRS), ("pairs_md5", md5(PAIRS)),
    ("pairs_rows", len(pairs)), ("pairs_unique_ids", len(pair_ids)), ("pairs_regulon_TF", len(pair_tfs)),
    ("pairs_regulon_name_matches_TF_plus_sign", sum(ok for *_, ok in pairs)),
    ("adj_file", ADJ), ("adj_md5", md5(ADJ)), ("adj_rows", n_adj_rows),
    ("adj_duplicate_ids_within_kept", adj_dup),
    ("gmt_file", GMT), ("gmt_md5", md5(GMT)), ("gmt_regulons", len(gmt_tfs)), ("gmt_tf_target_ids", len(gmt_ids)),
    ("gmt_ids_not_in_pairs", len(gmt_ids - pair_ids)),
    ("pairs_TFs_not_in_gmt", len(pair_tfs - gmt_tfs)),
    ("merged_rows", len(rows)),
    ("merged_found_in_adj", n_found),
    ("merged_missing_in_adj", len(rows) - n_found),
    ("merged_match_rate", f"{n_found/len(rows):.6f}"),
    ("merged_in_gmt_min10", n_gmt),
    ("importance_cutoff_applied", "no"),
    ("min_regulon_size_filter_applied", "no (main table = all 133 regulons; in_gmt_min10 is a flag only)"),
    ("tf_tf_network_or_clustering", "not done"),
    ("expression_correlation", "not done"),
    ("slurm_job_submitted", "no"),
    ("output_merged", merged_path),
]
with open(os.path.join(OUT, "run_info.tsv"), "w") as f:
    f.write("key\tvalue\n")
    for k, v in info:
        f.write(f"{k}\t{v}\n")

for k, v in info:
    print(f"{k}\t{v}")
for d in summ:
    print(d)
