"""52A 只读复检。进入教学目录执行，检查完整序列、模拟网络、峰表、对照和信号轨道。"""
import csv
import gzip
from collections import Counter
from pathlib import Path
from sys import exit

import pyBigWig

raw = Path("01_reference/raw")
tables = Path("01_reference/tables")
db = Path("02_database")


def check(ok, message):
    if not ok:
        exit(f"FAIL  52A  {message}")


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def fasta(f):
    result = {}
    for line in f:
        if line.startswith(">"):
            name = line[1:].strip()
            check(name not in result, name)
            result[name] = ""
        else:
            result[name] += line.strip()
    return result


# 从合成基因组按 BED 反取每条序列，单独检查反向链和特例。
with gzip.open(raw / "msu7/osa1_r7.asm.fa.gz", "rt") as f:
    genome = fasta(f)
sizes = {k: len(v) for k, v in genome.items()}
check(sizes == {"Chr1": 528000, "ChrSy": 4000}, "不是教学参考")
with (db / "promoters/promoters.fa").open() as f:
    seqs = fasta(f)
bed = {}
with (db / "promoters/promoters.bed").open() as f:
    for chrom, a, b, gene, score, strand in csv.reader(f, delimiter="\t"):
        a, b = int(a), int(b)
        check(gene not in bed and b-a == 2501 and 0 <= a < b <= sizes[chrom], gene)
        dna = genome[chrom][a:b]
        if strand == "-":
            dna = dna[::-1].translate(str.maketrans("TGCA", "ACGT"))
        check(seqs[gene] == dna and strand == ("-" if gene == "B01" else "+"), gene)
        bed[gene] = (chrom, a, b)
check(len(seqs) == len(bed) == 133 and bed["B04"][0] == "ChrSy", "启动子集合")
check(bed["SHADOW"][1] < bed["C04"][1]+1250 < bed["SHADOW"][2], "峰顶双重归属")
check(seqs["A01"][1246:1255] == seqs["B01"][1246:1255] == "AACCGGTAG", "正负链示例")
check("AACCGGTAG" not in seqs["B03"], "无位点示例")

net = read(Path("06_downstream/importance/demo52/tf_target.tsv"))
pairs = {(r["TF"], r["target"]) for r in net}
check(len(net) == len(pairs) == 26 and sum(t == g for t, g in pairs) == 1, "网络主键或自身项")
check(all(t in bed and g in bed for t, g in pairs), "网络基因不在教学参考中")
members = read(Path("04_network/regulons/demo52/members.tsv"))
check(len(members) == 26 and {(r["TF"], r["target"]) for r in members} == pairs, "成员表与网络不符")
check(all(int(r["is_self"]) == int(r["TF"] == r["target"]) for r in members + net), "自身项标记")
maps = read(db / "tf_mapping/tf_id_map.tsv")
check(Counter(r["source"] for r in maps) == {"GSE299004": 56, "GSE266156": 2, "GSE207402": 3, "Cold": 20}
      and len({r["gene_id"] for r in maps}) == 47 and len({r["record_id"] for r in maps}) == 81, "实验来源")

# 读完每个压缩的峰表。其他样本即使不在网络中也要可读。
files = list(raw.glob("GSE*/*/*.gz")) + list(raw.glob("GSE266156/*.gz"))
files += list((raw / "rice_cold_regulome/this_study").glob("*.gz"))
check(len(files) == 82, "81 个实验峰表和 1 个 HALO-GST 对照")
for path in files:
    with gzip.open(path, "rt") as f:
        rows = list(csv.reader(f, delimiter="\t"))
    if path.name.endswith(".xls.gz"):
        check(rows.pop(0)[4] == "abs_summit", path)
    check(rows, path)
    for r in rows:
        a, b = int(r[1]), int(r[2])
        check(0 <= a < b <= sizes[r[0]], path)
        if path.name.endswith(".narrowPeak.gz"):
            check(len(r) == 10 and -1 <= int(r[9]) < b-a, path)

# 独立读取 bigWig 分段，不允许有漏掉的碱基。再按若干手算值核对阈值示例。
cases = read(tables / "09_GSE299004_samples.tsv")
controls = read(tables / "10_GSE299004_controls.tsv")
check(len(cases) == 56 and len(controls) == 4 and len({r["gsm"] for r in cases+controls}) == 60, "轨道清单")
links = read(tables / "10_GSE299004_sample_controls.tsv")
plates = {r["gsm"]: r["plate_id"] for r in cases}
check(len(links) == 56 and {r["sample_gsm"] for r in links} == set(plates), "样本与对照关系数")
for r in links:
    plate = plates[r["sample_gsm"]]
    ids = {c["gsm"] for c in controls if c["plate_id"] == plate}
    check(r["plate_id"] == plate and r["control_count"] == "2" and len(ids) == 2 and
          sorted(r["control_gsms"].split(",")) == sorted(ids), r["sample_gsm"] + " 同板对照")
wanted = {("SIM02", "A05"): 6, ("SIM02", "A11"): 4, ("SIM01", "A10"): 0, ("SIM01", "A01"): 8,
          ("NEGP011", "A01"): 1, ("NEGP012", "A01"): 3, ("NEGP021", "A01"): 2, ("NEGP022", "A01"): 6}
for row in cases + controls:
    gsm = row["gsm"]
    folder = "controls" if gsm.startswith("NEG") else "bigWig"
    path = raw / "GSE299004" / folder / (gsm + "_SIM_dedup_norm.bw")
    check(path.stat().st_size == int(row["bigWig_bytes"]), path)
    with pyBigWig.open(str(path)) as track:
        check(track.chroms() == sizes, path)
        for chrom, width in sizes.items():
            end = 0
            for start, stop, value in track.intervals(chrom):
                check(start == end < stop and 0 <= value <= 8, path)
                end = stop
            check(end == width, path)
        for sample, gene in list(wanted):
            if sample == gsm:
                check(set(track.values(*bed[gene])) == {wanted.pop((sample, gene))}, (gsm, gene))
check(not wanted, "缺少阈值示例")
print("PASS  52A  promoters 133 assays 81 tracks 60 edges 25")
