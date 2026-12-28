"""只读复检。用 BED 和 bigWig 原始信号分段重算，不导入处理脚本。"""
import csv
import math
import statistics
from collections import defaultdict
from pathlib import Path
from sys import argv, exit

import pyBigWig

if len(argv) != 4:
    exit("用法：check_control_signal.py rice 07_validation/dap/rice 07_validation/signal/rice")
run = argv[1]
dap, out = map(Path, argv[2:])
tables = Path("01_reference/tables")
raw = Path("01_reference/raw/GSE299004")


def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def require(ok, label):
    if not ok:
        exit(f"FAIL  {label}")


def close(value, target):
    return math.isclose(float(value), target, rel_tol=1e-10, abs_tol=1e-12)


# 从第 09、10、34 步重建应有的样本和对照，与第 45 步记录独立比对。
plate = {r["gsm"]: r["plate_id"] for r in read(tables / "10_GSE299004_controls.tsv")}
samples = defaultdict(list)
for r in read(tables / "09_GSE299004_samples.tsv"):
    samples[r["tf_transcript_id"].split(".")[0]].append(r["gsm"])
    plate[r["gsm"]] = r["plate_id"]
negative = {r["sample_gsm"]: r["control_gsms"].split(",")
            for r in read(tables / "10_GSE299004_sample_controls.tsv")}
pairs = {(r["TF"], r["target"]) for r in read(Path("04_network/regulons") / run / "members.tsv")
         if r["TF"] != r["target"] and r["TF"] in samples}
status = {(r["TF"], r["target"]): r["status"] for r in read(dap / "edges.tsv")
          if r["source"] == "GSE299004"}
require(pairs and pairs == set(status), "TF–靶基因范围")
with Path("02_database/promoters/promoters.bed").open() as f:
    bed = {r[3]: (r[0], int(r[1]), int(r[2])) for r in csv.reader(f, delimiter="\t")}
peaks = {(r["TF"], r["target"], r["sample_id"]) for r in read(dap / "hits.tsv")
         if r["summit_inside"] == "1"}

paths = {f.name.split("_")[0]: f for folder in ("bigWig", "controls") for f in (raw/folder).glob("*.bw")}
wanted = defaultdict(set)
for tf, gene in pairs:
    for experiment in samples[tf]:
        for sample in negative[experiment] + [experiment]:
            require(plate[sample] == plate[experiment], "非同板对照")
            wanted[sample].add(gene)

# 把每段与启动子的交集长度乘以该段信号。检查缺口、重复覆盖和缺测值。
means = {}
for sample, genes in sorted(wanted.items()):
    with pyBigWig.open(str(paths[sample])) as bw:
        for gene in sorted(genes, key=bed.get):
            chrom, first, last = bed[gene]
            end = first
            total = 0
            for a, b, value in bw.intervals(chrom, first, last) or ():
                start = max(a, first)
                require(start == end and math.isfinite(value), f"分段错误 {sample} {gene}")
                end = min(last, b)
                total += (end-start) * value
            require(end == last, f"轨道不完整 {sample} {gene}")
            means[sample, gene] = total / (last-first)

expected = {(tf, g, s) for tf, g in pairs for s in samples[tf]}
counts = defaultdict(list)
for r in read(out / "by_sample.tsv"):
    tf, g, s = key = r["TF"], r["target"], r["sample_id"]
    require(key in expected, key)
    expected.remove(key)
    controls = negative[s]
    values = [means[c, g] for c in controls]
    value = means[s, g]
    median, maximum = statistics.median(values), max(values)
    match, above, high = key in peaks, value > median, value > maximum
    require(r["plate"] == plate[s] and r["controls"].split(",") == controls, key)
    recorded = r["control_means"].split(",")
    require(len(recorded) == len(values) and all(map(close, recorded, values)), key)
    require(close(r["experiment_mean"], value) and close(r["control_median"], median)
            and close(r["control_max"], maximum), key)
    require([int(r[k]) for k in ("summit","above_median","above_max")] == [match,above,high], key)
    counts[tf,g].append((match, above, high, match and above))
require(not expected, "缺少样本行")
for r in read(out / "by_edge.tsv"):
    pair = r["TF"], r["target"]
    require(pair in pairs and r["status"] == status[pair], pair)
    pairs.remove(pair)
    fields = ("profiles", "summit_profiles", "above_median_profiles", "above_max_profiles",
              "summit_above_median_profiles")
    require([int(r[k]) for k in fields] == [len(counts[pair]), *map(sum, zip(*counts[pair]))], pair)
require(not pairs, "缺少候选关系")
print("PASS  45  tracks", len(wanted), "edges", len(counts),
      "sample-edge rows", sum(map(len, counts.values())))
