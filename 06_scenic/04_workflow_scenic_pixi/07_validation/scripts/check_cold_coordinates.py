"""只读核实冷响应表的坐标约定。独立运行，不生成峰表或执行下游。"""
import csv
import gzip
import re
from pathlib import Path
from sys import exit

ref = Path("01_reference")
fasta = ref / "raw/msu7/osa1_r7.asm.fa.gz"
folder = ref / "raw/rice_cold_regulome/this_study"
with (ref / "tables/14_rice_cold_regulome.tsv").open() as handle:
    samples = [r for r in csv.DictReader(handle, delimiter="\t") if r["paper_source"] == "this_study"]

# 只比较作者第 7 列已有的正向基因组片段，不搜索或生成新 motif。
genome = {}
with gzip.open(fasta, "rt") as handle:
    for line in handle:
        if line.startswith(">"):
            chrom = line[1:].split()[0]
            genome[chrom] = []
        else:
            genome[chrom].append(line.strip())
for chrom in genome:
    genome[chrom] = "".join(genome[chrom]).upper()

tested = matched = bed_matches = left = right = 0
for sample in samples:
    count = 0
    with gzip.open(folder / sample["peak_file"], "rt") as peaks:
        for row in csv.reader(peaks, delimiter="\t"):
            chrom, start, end = row[0], int(row[1]), int(row[2])
            if row[5] != sample["tf_symbol"] or not 1 <= start <= end <= len(genome[chrom]):
                exit(f"峰表与清单或坐标不符 {sample['peak_file']}")
            count += 1
            if row[6] == "N.D.":
                continue
            items = re.findall(r"(\d+)\(([A-Za-z]+),[+-],[^)]+\)", row[6])
            if not items or len(items) != row[6].count("("):
                exit(f"无法解析 {sample['peak_file']} 第 {count} 行")
            for offset, word in items:
                pos = start - 1 + int(offset)
                stop = pos + len(word)
                if stop > end:
                    exit(f"第 7 列超出区间 {sample['peak_file']} 第 {count} 行")
                tested += 1
                left += pos == start - 1
                right += stop == end
                matched += genome[chrom][pos:stop] == word.upper()
                bed_matches += genome[chrom][pos + 1:stop + 1] == word.upper()
    if count != int(sample["peak_rows"]):
        exit(f"记录数不符 {sample['peak_file']}")
print("motif", tested, "start-1", matched, "BED", bed_matches, "left", left, "right", right)
if not left or not right or matched != tested or bed_matches >= matched:
    exit("请重新确认参考组装和坐标，不能套用本批起点转换。")
print("PASS  45  Cold  坐标与当前 MSU7 原件一致")
