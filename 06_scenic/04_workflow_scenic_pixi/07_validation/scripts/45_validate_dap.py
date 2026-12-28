"""第 45 步。比较第 42 步非自身边与同一 TF 的日本晴 DAP-seq 峰。
从项目根目录执行。先读 by_source.tsv，再看 edges.tsv 和原始命中 hits.tsv。
"""
import csv
import gzip
import math
from bisect import bisect_left
from collections import Counter, defaultdict
from pathlib import Path
from sys import argv, exit

if len(argv) != 3:
    exit("用法：45_validate_dap.py rice 07_validation/dap/rice")
run, out = argv[1], Path(argv[2])
if out.exists() or out.is_symlink():
    exit(f"{out} 已存在，请复检或换新目录。")

ref = Path("01_reference")
db = Path("02_database")
raw = ref / "raw"
tables = ref / "tables"
primary = "GSE299004"
sources = [primary, "GSE266156", "GSE207402", "Cold"]
nuclear = {f"Chr{i}" for i in range(1, 13)}
NA = "NA"


def read(path):
    with path.open(encoding="utf-8") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def write(name, fields, rows):
    with (out / name).open("x", encoding="utf-8", newline="") as handle:
        table = csv.writer(handle, delimiter="\t", lineterminator="\n")
        table.writerow(fields.split())
        table.writerows(rows)


# 1. 只按 TF 的确切 MSU7 基因号配对。样本来源、板号和阴性对照可追溯。
mapping = {}
for row in read(db / "tf_mapping/tf_id_map.tsv"):
    key = row["source"], row["record_id"]
    if key[0] in sources:
        if row["status"] != "mapped" or key in mapping or row["gene_id"] in ("", "."):
            exit(f"第 17 步的样本编号不唯一或未映射 {key}")
        mapping[key] = row["gene_id"]

profiles = defaultdict(list)
study = {}
seen = set()


def register(source, sample, identifier, path, plate, controls, expected=None):
    key = source, sample
    tf = mapping[key]
    if key in seen or tf != identifier or study.get(tf, source) != source:
        exit(f"重复或冲突的实验来源 {key}，请检查 01 与 17 的清单。")
    if not path.is_file() or (expected and path.stat().st_size != int(expected)):
        exit(f"缺失或大小不符 {path}")
    seen.add(key)
    study[tf] = source
    profiles[tf].append((sample, path, plate, controls))


controls = defaultdict(list)
for row in read(tables / "10_GSE299004_controls.tsv"):
    if row["tf_id"] != "negative_control" or row["genotype"] != "Nipponbare":
        exit("请核对第 10 步的阴性对照。")
    controls[row["plate_id"]].append(row["gsm"])
for row in read(tables / "09_GSE299004_samples.tsv"):
    gsm, plate = row["gsm"], row["plate_id"]
    if (row["genotype"] != "Nipponbare" or row["tf_source_species"] != "Oryza_sativa_Nipponbare"
            or not controls[plate]):
        exit(f"样本或对照不符 {gsm}")
    path = raw / primary / "narrowPeak" / f"{gsm}_{row['geo_title']}_peaks.narrowPeak.gz"
    register(primary, gsm, row["tf_transcript_id"].split(".")[0], path, plate,
             ",".join(sorted(controls[plate])), row["narrowPeak_bytes"])

for source, step, subfolder in [("GSE266156", "12", ""), ("GSE207402", "13", "experiments")]:
    for row in read(tables / f"{step}_{source}_samples.tsv"):
        if row["role"] == "experiment":
            if row["dna_cultivar"] != "Nipponbare":
                exit(f"请检查品种 {row['gsm']}")
            register(source, row["gsm"], mapping[source, row["gsm"]],
                     raw / source / subfolder / row["peak_file"], NA, row["control_gsm"], row["peak_bytes"])

for row in read(tables / "14_rice_cold_regulome.tsv"):
    if row["paper_source"] == "this_study" and row["dna_cultivar"] == "Nipponbare":
        path = raw / "rice_cold_regulome/this_study" / row["peak_file"]
        register("Cold", row["gene_id"], row["gene_id"], path, NA, NA)
if seen != set(mapping) or len(seen) != 81 or len(study) != 47:
    exit("本版需要 81 份日本晴实验峰表、47 个 TF，请核对第 17 步。")


# 2. 内部和输出统一为从 0 开始、右端不含的区间。保留起点和负链信息。
with (db / "gene_annotation/chrom.sizes").open() as handle:
    sizes = {c: int(n) for c, n in csv.reader(handle, delimiter="\t")}
promoter = {}
index = defaultdict(list)
for row in read(db / "promoters/promoters.tsv"):
    gene, chrom, strand = row["gene_id"], row["chrom"], row["strand"]
    start, end = int(row["start_1based"]) - 1, int(row["end_1based"])
    tss = int(row["tss_1based"]) - 1
    lo, hi = (2000, 500) if strand == "+" else (500, 2000)
    if (gene in promoter or strand not in ("+", "-") or not 0 <= tss < sizes[chrom]
            or (start, end) != (max(0, tss - lo), min(sizes[chrom], tss + hi + 1))):
        exit(f"启动子不符合第 18 步窗口 {gene}")
    promoter[gene] = chrom, start, end, strand, tss
    index[chrom].append((start, end, gene))
for group in index.values():
    group.sort()

genes = set()
universe = set()
for row in read(Path("03_expression/gene_filter") / run / "gene_filter.tsv"):
    gene = row["gene_id"]
    if gene in genes or row["keep"] not in ("TRUE", "FALSE"):
        exit(f"过滤表异常 {gene}")
    genes.add(gene)
    if row["keep"] == "TRUE":
        universe.add(gene)
if genes != set(promoter):
    exit("第 27 步基因全集与第 18 步不符。")

members = {}
for row in read(Path("04_network/regulons") / run / "members.tsv"):
    key = row["TF"], row["target"]
    if key in members:
        exit(f"第 34 步配对重复 {key}")
    members[key] = row
targets = defaultdict(dict)
for row in read(Path("06_downstream/importance") / run / "tf_target.tsv"):
    tf, gene = row["TF"], row["target"]
    member = members.pop((tf, gene), None)
    if (not member or tf not in universe or gene not in universe
            or row["is_self"] != str(int(tf == gene))
            or any(member[k] != row[k] for k in ("regulon", "is_self", "motif_grade"))):
        exit(f"第 34、42 步配对或自身标记异常 {tf} {gene}")
    if tf != gene:
        weight = float(row["importance"])
        if not 0 < weight < math.inf or not math.isclose(weight, float(member["weight"]), rel_tol=1e-10, abs_tol=1e-12):
            exit(f"边权异常 {tf} {gene}")
        targets[tf][gene] = row
if members or not targets:
    exit("第 42 步缺少成员或没有非自身边。")



# 3. narrowPeak 用列十的峰顶偏移。XLS 及本批冷响应表的起点减 1，终点不变。
def peaks(path, source):
    with gzip.open(path, "rt") as handle:
        rows = csv.reader(handle, delimiter="\t")
        if source == "GSE266156" and next(rows)[4] != "abs_summit":
            exit(f"峰表格式不符 {path}")
        for number, r in enumerate(rows, 1):
            chrom = r[0].replace("chr", "Chr")
            left, right = int(r[1]), int(r[2])
            summit = None
            if source == "Cold":
                # 作者表虽以 bed.gz 结尾，本版的第 7 列定位按起点减 1 可逐项复现。
                left -= 1
            elif source == "GSE266156":
                if float(r[8]) < -math.log10(0.05):
                    continue
                left -= 1
                summit = int(r[4]) - 1
            elif int(r[9]) != -1:
                summit = left + int(r[9])
            if not 0 <= left < right <= sizes[chrom] or (summit is not None and not left <= summit < right):
                exit(f"峰区间或峰顶越界 {path} {number}")
            yield number, chrom, left, right, summit


def overlaps(chrom, left, right):
    # 只查可能相交的起点。最长 2501 bp，首尾相接的两个区间不重叠。
    group = index[chrom]
    lo = bisect_left(group, (left - 2500,))
    hi = bisect_left(group, (right,))
    return [(a, b, gene) for a, b, gene in group[lo:hi] if b > left]


def available(source):
    if source == primary:
        return universe
    return {gene for gene in universe if promoter[gene][0] in nuclear}


# 仅标记 HALO-GST 背景。作者提交的 withNeg 实验表不做二次扣除。
halo = set()
if "GSE207402" in {study.get(tf) for tf in targets}:
    control, = (raw / "GSE207402/controls").glob("*.narrowPeak.gz")
    for _, chrom, left, right, _ in peaks(control, "GSE207402"):
        halo.update(g for _, _, g in overlaps(chrom, left, right))


# 4. 单侧 Fisher 精确检验。固定候选数 n，从 N 个基因的 K 个命中中至少抽到 k 个。
def greater(N, K, n, k):
    ways = sum(math.comb(K, x) * math.comb(N - K, n - x) for x in range(k, min(n, K) + 1))
    return ways / math.comb(N, n)


edge_rows, hits, assays, by_tf = [], [], [], []
tests = defaultdict(list)
for tf in sorted(profiles):
    for sample, path, plate, negative in profiles[tf]:
        assays.append([study[tf], tf, sample, plate, negative, str(path), len(targets.get(tf, {}))])

for tf, candidates in sorted(targets.items()):
    source = study.get(tf, NA)
    pool = available(source) - {tf} if source != NA else set()
    measured = pool.intersection(candidates)
    overlap = defaultdict(set)
    inside = defaultdict(set)
    regions = defaultdict(list)
    unique = set()
    bed_alt = set()

    # 命中背景时也只计基因，不计峰数。明细仅保存候选边的峰。
    for sample, path, _, _ in profiles[tf]:
        for number, chrom, left, right, summit in peaks(path, source):
            windows = overlaps(chrom, left, right)
            count = sum(a <= summit < b for a, b, _ in windows) if summit is not None else NA
            for a, b, gene in windows:
                if gene not in pool:
                    continue
                overlap[gene].add(sample)
                in_window = summit is not None and a <= summit < b
                if in_window:
                    inside[gene].add(sample)
                if source == "Cold" and left + 1 < min(b, right):
                    bed_alt.add(gene)
                if gene not in measured:
                    continue
                if in_window:
                    regions[gene].append((sample, left, right))
                    if count == 1:
                        unique.add(gene)
                strand, tss = promoter[gene][3:]
                distance = NA if summit is None else (summit - tss) * (1 if strand == "+" else -1)
                hits.append([tf, gene, sample, number, chrom, left, right, min(b, right) - max(a, left),
                             summit if summit is not None else NA, int(in_window) if summit is not None else NA,
                             distance, count])

    # 多个峰顶、多个模块都不会把同一条边算成多条。Cold 是合并表，不推算重复数。
    supported = set(overlap if source == "Cold" else inside)
    n = len(measured)
    k = len(measured & supported)
    n_multi = n_shared = n_unique = 0
    for gene, row in sorted(candidates.items()):
        chrom, start, end, strand, _ = promoter[gene]
        values = [NA] * 6
        if gene not in measured:
            status = "NO_ASSAY" if source == NA else "OUT_OF_SCOPE"
        elif source == "Cold":
            status = "COLD_OVERLAP" if gene in overlap else "NO_OVERLAP"
            values = [len(overlap[gene]), NA, NA, NA, NA, int(gene in bed_alt)]
        else:
            n_peak, n_top = len(overlap[gene]), len(inside[gene])
            region = regions[gene]
            shared = any(i != j and a < d and c < b for i, a, b in region for j, c, d in region)
            if n_top >= 2:
                status = "SUMMIT_MULTI"
            elif n_top == 1:
                status = "SUMMIT_ONE"
            else:
                status = "INTERVAL_ONLY" if n_peak else "NO_OVERLAP"
            n_multi += n_top >= 2
            n_shared += shared
            n_unique += gene in unique
            values = [n_peak, n_top, int(shared), int(gene in unique),
                      int(gene in halo) if source == "GSE207402" else NA, NA]
        edge_rows.append([tf, gene, row["importance"], row["motif_grade"], source,
                          chrom, start, end, strand, len(profiles[tf]), *values, status])

    other = len(pool) - n
    other_hit = len(supported) - k
    score = k / n if n else NA
    background = other_hit / other if other else NA
    fold = score / background if n and other and other_hit else NA
    repeat = [n_multi, n_shared, n_unique] if n and source != "Cold" else [NA] * 3
    summary = [tf, source, len(candidates), len(profiles[tf]), n, k if n else NA, *repeat, score,
               other if source != NA else NA, other_hit if source != NA else NA, background, fold, NA, NA]
    if n and other:
        summary[-2] = greater(len(pool), len(supported), n, k)
        tests[source].append(summary)
    by_tf.append(summary)

# 各研究内分别对 TF 做 BH 校正。统计列表最后两列是 P 值和校正值，均不适用于单条边。
for group in tests.values():
    group.sort(key=lambda r: r[-2])
    q = 1.0
    for i in range(len(group), 0, -1):
        q = min(q, group[i - 1][-2] * len(group) / i)
        group[i - 1][-1] = q

categories = "SUMMIT_MULTI SUMMIT_ONE INTERVAL_ONLY COLD_OVERLAP NO_OVERLAP OUT_OF_SCOPE NO_ASSAY"
totals = []
for source in sources + [NA]:
    tf_list = [r for r in by_tf if r[1] == source]
    counts = Counter(r[-1] for r in edge_rows if r[4] == source)
    totals.append([source, len(tf_list), sum(counts.values()), sum(r[4] for r in tf_list),
                   *[counts[name] for name in categories.split()]])

out.mkdir(parents=True)
write("by_source.tsv", "source TFs edges tested " + categories, totals)
write("by_tf.tsv", "TF source edges profiles tested hits multi shared_region unique_summit "
      "rate other_genes other_hits other_rate fold p_greater q_BH", by_tf)
write("edges.tsv", "TF target importance motif_grade source chrom start0 end0 strand profiles "
      "overlap_profiles summit_profiles shared_region unique_summit halo_overlap cold_bed_alt status", edge_rows)
write("hits.tsv", "TF target sample_id peak_row chrom start0 end0 overlap_bp summit0 "
      "summit_inside signed_distance promoters_at_summit", hits)
write("assays.tsv", "source TF sample_id plate controls peak_file candidate_edges", assays)
print("DONE  45  TF", len(by_tf), "edges", len(edge_rows), "tested", sum(r[4] for r in by_tf))
print(out / "by_source.tsv")
