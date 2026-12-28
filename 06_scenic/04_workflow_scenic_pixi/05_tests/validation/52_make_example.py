"""52A 生成第 45–51 步的教学输入。仅使用合成数据，不读取正式参考文件。
从项目根目录运行 52_make_example.py validation52。结果在 05_tests/results/validation52。
完成后进入新目录，先复检参考文件，再单独准备表达矩阵。绝不在正式项目根目录造模拟参考。
"""
import csv
import gzip
import re
from pathlib import Path
from sys import argv, exit

import pyBigWig

if len(argv) != 2 or not re.fullmatch("[A-Za-z0-9_-]+", argv[1]) or not Path("05_tests/validation").is_dir():
    exit(__doc__)
out = Path("05_tests/results") / argv[1]
if out.exists() or out.is_symlink():
    exit(f"{out} 已存在。请直接复检或使用新的教学目录名。")
out.mkdir(parents=True)
tables = out / "01_reference/tables"
raw = out / "01_reference/raw"
db = out / "02_database"
run = "demo52"


def text(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="utf-8") as f:
        f.write(data)


def table(path, columns, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        if columns:
            writer.writerow(columns.split())
        writer.writerows(rows)


def zipped(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("xb") as f:
        f.write(gzip.compress(data.encode("ascii"), mtime=0))
    return path.stat().st_size


def lines(rows):
    return "".join("\t".join(map(str, row)) + "\n" for row in rows)


# 1. 每个候选用一个易读编号。四个 LOC 编号是 45 步复检固定的格式占位，所有观测均为模拟。
targets = {
    "DEMO_A": [f"A{i:02}" for i in range(1, 12)],
    "DEMO_B": ["B01", "B02", "B03", "B04"],
    "DEMO_C": ["C01", "C02", "C03", "C04"],
    "DEMO_D": ["D01"],
}
wrky = "LOC_Os01g43650"
bzip = {"OsBZIP42": "LOC_Os05g41070", "OsBZIP69": "LOC_Os08g43600", "OsBZIP77": "LOC_Os09g36910"}
cold = [f"DEMO_COLD{i:02}" for i in range(1, 21)]
extra = {wrky: ["A01"], bzip["OsBZIP42"]: ["B01"], cold[0]: ["A01", "B04"], "DEMO_X": ["A01"]}
padding = [f"DEMO_PAD{i:02}" for i in range(1, 20)]
background = [f"BG{i:02}" for i in range(1, 65)]
genes = [g for group in targets.values() for g in group] + background
genes += list(targets) + padding + [wrky, *bzip.values(), *cold, "DEMO_X"]

# 2. 规则重复的短参考。B04 单独放在 ChrSy，另加一个未通过表达过滤的重叠启动子。
#    位点用确定性矩阵，9、7、10 bp 分别演示常规、严格阈值不可评估和半碱基距离。
words = {"SIM9": "AACCGGTAG", "SIM7": "GGCATTC", "SIM10": "AGGTCCATTG"}
matrix = {g: "SIM9" for g in genes}
matrix.update(A02="SIM7", A04="SIM10")
promoters = {}
for i, gene in enumerate(genes):
    chrom = "ChrSy" if gene == "B04" else "Chr1"
    start = 400 if chrom == "ChrSy" else 400 + 4000*i
    promoters[gene] = (chrom, start, "-" if gene == "B01" else "+")
promoters["SHADOW"] = ("Chr1", promoters["C04"][1] + 1100, "+")
genome = {"Chr1": list("ACGT" * (1000*len(genes))), "ChrSy": list("ACGT" * 1000)}


def reverse(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


for group in targets.values():
    for gene in group:
        if gene == "B03":
            continue
        chrom, a, strand = promoters[gene]
        word = words[matrix[gene]]
        left = a + 1250 - (len(word)-1)//2
        genome[chrom][left:left+len(word)] = reverse(word) if strand == "-" else word

genome = {k: "".join(s) for k, s in genome.items()}
sizes = [(chrom, len(seq)) for chrom, seq in genome.items()]
zipped(raw / "msu7/osa1_r7.asm.fa.gz", "".join(f">{k}\n{s}\n" for k, s in genome.items()))
table(db / "gene_annotation/chrom.sizes", "", sizes)
bed, coords, fasta, repeats = [], [], [], []
for i, (gene, (chrom, a, strand)) in enumerate(promoters.items()):
    b = a + 2501
    bed.append([chrom, a, b, gene, 0, strand])
    tss = a + (2000 if strand == "+" else 500)
    coords.append([gene, chrom, a+1, b, strand, tss+1])
    seq = genome[chrom][a:b]
    fasta.append(f">{gene}\n{seq if strand == '+' else reverse(seq)}\n")
    # 两段重复有交集，核对第 47 步会计算并集长度。
    for start, end in [(11, 50), (41, 80 + i % 3)]:
        repeats.append([chrom, "SIM", "repeat_region", a+start, a+end, ".", ".", ".", "."])
zipped(raw / "msu7_repeats/osa1_r7.asm.repeat_masked.gff3.gz", lines(repeats))
table(db / "promoters/promoters.bed", "", bed)
table(db / "promoters/promoters.tsv", "gene_id chrom start_1based end_1based strand tss_1based", coords)
text(db / "promoters/promoters.fa", "".join(fasta))

# 3. 同一套模拟矩阵分别给正式扫描和独立复检使用。网络额外放一条自身项。
meme = "MEME version 4\n\nALPHABET= ACGT\n\nstrands: + -\n\n"
for mid, word in words.items():
    ppm = [[int(base == x) for x in "ACGT"] for base in word]
    meme += f"MOTIF {mid}\nletter-probability matrix: alength= 4 w= {len(word)}\n" + lines(ppm) + "\n"
    cb = [[v*1000 for v in row] for row in ppm]
    text(db / "clusterbuster/motifs" / (mid + ".cb"), f">{mid}\n" + lines(cb))
text(db / "motif_selection/selected.meme", meme)
network, pairs = [], set()
for tf, group in (targets | extra).items():
    for gene in group:
        mid = matrix[gene]
        pairs.add((tf, mid))
        network.append([tf, gene, tf+"(+)", 0, "0.5", "0.5", 1, mid+":C"])
network.append(["DEMO_A", "DEMO_A", "DEMO_A(+)", 1, "1", "NA", 1, "SIM9:C"])
cols = "TF target regulon is_self weight importance in_gmt motif_grade"
table(out / "04_network/regulons" / run / "members.tsv", cols, network)
table(out / "06_downstream/importance" / run / "tf_target.tsv", cols, network)
table(db / "motif_selection/selected_pairs.tsv", "gene_id motif_id grade", [(t, m, "C") for t, m in sorted(pairs)])
table(db / "cistarget_filtered/motif_annotations.tbl", "#motif_id gene_name description",
      [(m, t, "grade=C simulated") for t, m in sorted(pairs)])


# 4. 生成真正的 bigWig。每条染色体全覆盖，真实零与缺测分开。每个窗口用固定均值。
def track(path, values, default=0):
    path.parent.mkdir(parents=True, exist_ok=True)
    with pyBigWig.open(str(path), "w") as bw:
        bw.addHeader(sizes, maxZooms=0)
        for chrom, length in sizes:
            regions = sorted((promoters[g][1], v) for g, v in values.items() if promoters[g][0] == chrom)
            last = 0
            for a, value in regions:
                if last < a:
                    bw.addEntries([chrom], [last], ends=[a], values=[float(default)])
                last = a + 2501
                bw.addEntries([chrom], [a], ends=[last], values=[float(value)])
            bw.addEntries([chrom], [last], ends=[length], values=[float(default)])
    return path.stat().st_size


def peak(gene, left, right, summit):
    chrom, a, strand = promoters[gene]
    center = a + 1250
    return [chrom, center+left, center+right, "SIM", 50, ".", 5, 4, 3,
            -1 if summit is None else summit-left]


# 位移均相对模拟窗口中心。A06 两峰相交但峰顶不互相覆盖，A07 两峰分离。
def sample_peaks(gene, copy):
    if gene == "A10" or (gene == "A08" and copy == 1):
        return []
    if gene == "A09":
        return [peak(gene, -80, 80, None)]
    if gene == "A06":
        return [peak(gene, -90, 20, -70) if copy == 0 else peak(gene, -20, 90, 60)]
    if gene == "A07":
        return [peak(gene, -250, -150, -200) if copy == 0 else peak(gene, 150, 250, 200)]
    delta = {"A03": 50, "A04": -50, "C02": 25}.get(gene, 10)
    rows = [peak(gene, -250, 251, copy*delta)]
    if gene == "B02":
        # 这对峰间距更小，会被固定峰对法选中，但它不含共同位点。
        rows.append(peak(gene, 600, 901, 750+copy))
    return rows


primary = raw / "GSE299004"
controls, on_plate = [], {}
for plate, levels in {"P01": [1, 3], "P02": [2, 6]}.items():
    ids = []
    for i, level in enumerate(levels, 1):
        name = f"NEG{plate}{i}"
        ids.append(name)
        n = track(primary / "controls" / f"{name}_SIM_dedup_norm.bw", {}, level)
        controls.append([name, "SIM", plate, "negative_control", "Nipponbare", n])
    on_plate[plate] = ",".join(ids)
table(tables / "10_GSE299004_controls.tsv", "gsm geo_title plate_id tf_id genotype bigWig_bytes", controls)

# 保留 45 步要求的清单结构。只有前 4 个模拟 TF 在本网络中有 GSE299004 型候选。
samples, mapping, links = [], [], []
experiments = [(tf, j) for tf in targets for j in (0, 1)]
experiments += [(padding[i % len(padding)], i % 2) for i in range(48)]
for i, (tf, j) in enumerate(experiments, 1):
    gsm = f"SIM{i:02}"
    plate = "P01" if j == 0 or tf == "DEMO_D" else "P02"
    group = targets.get(tf, [])
    # 让一小部分非候选背景也有峰，使背景期望可计算。
    selected = group + background[::5] if group else ["BG01"]
    peaks = [row for gene in selected for row in sample_peaks(gene, j)]
    size = zipped(primary / "narrowPeak" / f"{gsm}_SIM_peaks.narrowPeak.gz", lines(peaks))
    values = {g: 8 for g in selected}
    for gene in group:
        if gene in ("A05", "B04", "C03") and j == 1:
            values[gene] = 6  # 恰好等于 P02 最高对照
        if gene == "A11" and j == 1:
            values[gene] = 4  # 恰好等于 P02 对照中位数
        if gene == "A10":
            values[gene] = 0
    bw = track(primary / "bigWig" / f"{gsm}_SIM_dedup_norm.bw", values)
    samples.append([gsm, "SIM", tf+".1", plate, "Nipponbare", "Oryza_sativa_Nipponbare", size, bw])
    links.append([gsm, tf+".1", plate, 2, on_plate[plate]])
    mapping.append(["GSE299004", gsm, tf, "mapped"])
table(tables / "09_GSE299004_samples.tsv",
      "gsm geo_title tf_transcript_id plate_id genotype tf_source_species narrowPeak_bytes bigWig_bytes", samples)
table(tables / "10_GSE299004_sample_controls.tsv",
      "sample_gsm tf_transcript_id plate_id control_count control_gsms", links)

# 5. 其他格式只用极短的演示记录。XLS 和冷响应峰的起点从 1 开始。
others = []
for i in (1, 2):
    name = f"SIMW{i}"
    path = raw / "GSE266156" / (name + ".xls.gz")
    chrom, a, strand = promoters["A01"]
    xls = [["chr", "start", "end", "length", "abs_summit", "pileup", "p", "fold", "q"],
           [chrom, a+1001, a+1500, 500, a+1251, 9, 5, 3, 3 if i == 1 else 1]]
    others.append([name, "experiment", "Nipponbare", "SIMCTRL", path.name, zipped(path, lines(xls))])
    mapping.append(["GSE266156", name, wrky, "mapped"])
table(tables / "12_GSE266156_samples.tsv", "gsm role dna_cultivar control_gsm peak_file peak_bytes", others)
others = []
for i, (protein, tf) in enumerate([*bzip.items(), ("HALO-GST", None)], 1):
    name = f"SIMZ{i}"
    path = raw / "GSE207402" / ("experiments" if tf else "controls") / (name + ".narrowPeak.gz")
    n = zipped(path, lines([peak("B01", -30, 30, 0)]))
    others.append([name, protein, "experiment" if tf else "control", "Nipponbare", "SIMZ4", path.name, n])
    if tf:
        mapping.append(["GSE207402", name, tf, "mapped"])
table(tables / "13_GSE207402_samples.tsv", "gsm protein role dna_cultivar control_gsm peak_file peak_bytes", others)
others = []
for gene in cold:
    path = raw / "rice_cold_regulome/this_study" / (gene + ".bed.gz")
    word = genome["Chr1"][400:409]
    zipped(path, lines([["Chr1", 401, 409, "SIM", 1, gene, f"0({word},+,SIM)"]]))
    others.append([gene, gene, "this_study", "Nipponbare", path.name, 1])
    mapping.append(["Cold", gene, gene, "mapped"])
table(tables / "14_rice_cold_regulome.tsv", "gene_id tf_symbol paper_source dna_cultivar peak_file peak_rows", others)
table(db / "tf_mapping/tf_id_map.tsv", "source record_id gene_id status", mapping)
print("DONE  52A  SIMULATED  assays", len(mapping), "promoters", len(promoters), "edges", len(network)-1, out)
