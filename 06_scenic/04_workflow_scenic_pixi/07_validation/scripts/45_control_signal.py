"""第 45 步可选信号核对。只比较 GSE299004 的同板轨道，不改变峰表或边的分类。"""
import csv
import math
import statistics
from collections import defaultdict
from pathlib import Path
from sys import argv, exit

import pyBigWig

if len(argv) != 3:
    exit("用法：45_control_signal.py 07_validation/dap/rice 07_validation/signal/rice")
dap, out = map(Path, argv[1:])
if out.exists() or out.is_symlink():
    exit(f"{out} 已存在，请复检或换目录。")

raw = Path("01_reference/raw/GSE299004")
tables = Path("01_reference/tables")


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(name, columns, rows):
    with (out / name).open("x", newline="") as f:
        table = csv.writer(f, delimiter="\t", lineterminator="\n")
        table.writerow(columns.split())
        table.writerows(rows)


# 按样本收集要读取的启动子，同一板多个 TF 共享的对照只需打开一次。
assays = defaultdict(list)
tracks = {}
for folder, name in [("bigWig", "09_GSE299004_samples.tsv"), ("controls", "10_GSE299004_controls.tsv")]:
    for r in read(tables / name):
        sample = r["gsm"]
        path = raw / folder / f"{sample}_{r['geo_title']}_dedup_norm.bw"
        tracks[sample] = (r["plate_id"], path, int(r["bigWig_bytes"]))

for r in read(dap / "assays.tsv"):
    if r["source"] == "GSE299004":
        ids = r["controls"].split(",")
        sample, plate = r["sample_id"], r["plate"]
        if any(tracks[i][0] != plate for i in [sample] + ids):
            exit(f"板号不符 {sample}")
        assays[r["TF"]].append((sample, plate, ids))

summits = {(r["TF"], r["target"], r["sample_id"]) for r in read(dap / "hits.tsv")
           if r["summit_inside"] == "1"}
candidates = [r for r in read(dap / "edges.tsv") if r["source"] == "GSE299004"]
if not candidates:
    exit("此批没有可用于 GSE299004 同板比较的候选边。")
queries = defaultdict(dict)
for r in candidates:
    interval = (r["chrom"], int(r["start0"]), int(r["end0"]))
    for sample, _, controls in assays[r["TF"]]:
        for gsm in [sample] + controls:
            queries[gsm][r["target"]] = interval

# 整个启动子逐碱基取已归一化的值，包含真实零。遇到缺测就停止，不用零代替。
means = {}
for gsm, regions in sorted(queries.items()):
    plate, path, size = tracks[gsm]
    if path.stat().st_size != size:
        exit(f"请检查轨道 {gsm}")
    with pyBigWig.open(str(path)) as bw:
        for gene, (chrom, a, b) in sorted(regions.items(), key=lambda item: item[1]):
            signal = bw.values(chrom, a, b)
            value = math.fsum(signal) / (b - a)
            if len(signal) != b - a or not math.isfinite(value):
                exit(f"信号缺失 {gsm} {gene}")
            means[gsm, gene] = value

# 同板对照中位数和最大值是描述性参照，不当作显著性阈值。
details, summary = [], []
for r in candidates:
    tf, gene = r["TF"], r["target"]
    n_summit = above = strong = both = 0
    for sample, plate, controls in assays[tf]:
        value = means[sample, gene]
        negative = [means[gsm, gene] for gsm in controls]
        median, maximum = statistics.median(negative), max(negative)
        inside = (tf, gene, sample) in summits
        n_summit += inside
        above += value > median
        strong += value > maximum
        both += inside and value > median
        details.append([tf, gene, sample, plate, int(inside), value, ",".join(controls),
                        ",".join(map(str, negative)), median, maximum, int(value > median), int(value > maximum)])
    if n_summit != int(r["summit_profiles"]) or len(assays[tf]) != int(r["profiles"]):
        exit(f"峰表与样本计数不符 {tf} {gene}")
    summary.append([tf, gene, r["status"], r["profiles"], n_summit, above, strong, both])

out.mkdir(parents=True)
write("by_sample.tsv", "TF target sample_id plate summit experiment_mean controls control_means "
      "control_median control_max above_median above_max", details)
write("by_edge.tsv", "TF target status profiles summit_profiles above_median_profiles "
      "above_max_profiles summit_above_median_profiles", summary)
print("DONE  45  tracks", len(queries), "edges", len(summary), "sample-edge rows", len(details))
print(out / "by_edge.tsv")
