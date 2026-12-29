"""57B 只读复检。从 ENA 每个 run 和论文补充表原始 ZIP 重建 44 份文库、16 个样本。"""
import csv
import gzip
import io
import re
import sys
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path
from zipfile import ZipFile

if len(sys.argv)!=3 or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*",sys.argv[2]):
    sys.exit("用法  check_sources.py 上游根目录 运行名")
atlas, run = Path(sys.argv[1]), sys.argv[2]
base = Path("08_sample_audit")
out = base / "sources" / run


def check(ok, item):
    if not ok:
        sys.exit(f"FAIL  {item}")


def index(path, key, delim="\t"):
    with path.open(encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f,delimiter=delim))
    result = {r[key]:r for r in rows}
    check(len(result)==len(rows) and "" not in result, path)
    return result


# 依据每个 ENA 标题和 SRR 反查输出，防止把一次上机当作一份样本。
ena = index(atlas/"raw_data/metadata/ENA_RunTable.tsv","run_accession")
sra = index(atlas/"SraRunTable.csv","Run",",")
lib = index(out/"libraries.tsv","GSM")
check(sra.keys()==ena.keys() and len(ena)==129, "SRR 集合")
check(len(lib)==44 and Counter(k for r in lib.values() for k in r["SRRs"].split(","))==
      Counter(ena.keys()), "每个 SRR 必须出现一次")
with gzip.open(base/"inputs/GSE232863_family.soft.gz","rt") as h:
    soft = h.read().split("^SAMPLE = ")[1:]
check({s.splitlines()[0] for s in soft}==set(lib) and len(soft)==44,"GEO 样本")
for block in soft:
    gsm = block.splitlines()[0]
    row = lib[gsm]
    for field in ("tissue","genotype","treatment"):
        check(f"!Sample_characteristics_ch1 = {field}: {row[field]}\n" in block,gsm)
    check("!Sample_relation = SRA:" in block and "="+row["SRX"]+"\n" in block,gsm)
    title = next(t.split(" = ")[1] for t in block.splitlines() if t.startswith("!Sample_title = "))
    check(all(ena[k]["sample_title"]==title for k in row["SRRs"].split(",")),gsm)
    check(int(row["n_runs"])==len(row["SRRs"].split(",")),gsm)

by_sample = {}
for srr, entry in ena.items():
    a = sra[srr]
    g = lib[a["Library Name"]]
    title = entry["sample_title"]
    kind = "RNA" if entry["library_strategy"]=="RNA-Seq" else "ATAC"
    sample = title.removeprefix("Rice-sc"+kind+"-").replace("-","_")
    organ,rep = sample.rsplit("_",1)
    scope = "extra_stage" if organ.startswith("Spikelet_s") else "atlas"
    pair = (sample,kind)
    check(by_sample.setdefault(pair,g["GSM"])==g["GSM"],pair)
    check(entry["study_accession"]==a["BioProject"]=="PRJNA974167" and
          entry["experiment_accession"]==a["Experiment"]==g["SRX"] and
          entry["sample_accession"]==a["BioSample"]==g["BioSample"] and
          srr in g["SRRs"].split(","),srr)
    check([g[k] for k in ("sample","assay","organ","replicate","scope")]==
          [sample,kind,organ,rep,scope],srr)
    check(g["genotype"]==a["genotype"]=="Nipponbare" and
          all(g[k]==a[k] for k in ("stage","tissue","treatment")),srr)
check(len(by_sample)==44 and sum(r["scope"]=="atlas" for r in lib.values())==32,"文库数")
check({r["organ"] for r in lib.values() if r["scope"]!="atlas"}==
      {"Spikelet_s3","Spikelet_s4","Spikelet_s6"},"额外时期")

# 直接从原始压缩包获取数值列，按补充表 1 原始行序和图 1b 独立转录值对照。
with ZipFile(atlas/"table/41586_2025_9251_MOESM3_ESM.zip") as package:
    sheet = package.read("2024-03-04957E-s3/Supplementary_Table_1.xlsx")
with ZipFile(io.BytesIO(sheet)) as book:
    xml = ET.fromstring(book.read("xl/worksheets/sheet1.xml"))
numbers = {c.get("r"):c.findtext("{*}v") for c in xml.findall(".//{*}c") if not c.get("t")}
labels = ["Root","Culm","Leaf","Flag_Leaf","SAM","Tiller_Bud","SP","Spikelet"]
fig = [31108,19740,13771,5563,13791,8858,17457,6276]
reference = index(atlas/"results/analysis_2026/step14D_author_reference/author_cells_by_sample.csv",
                  "sample",",")
author = index(base/"author"/run/"samples.tsv","sample")
samples = index(out/"samples.tsv","sample")
organs = index(out/"organs.tsv","organ")
check(set(organs)==set(labels) and len(reference)==len(samples)==len(author)==16,"主图谱范围")
for i, organ in enumerate(labels):
    count = umi = singles = 0
    for rep in (1,2):
        name = f"{organ}_Rep{rep}"
        a, r = author[name], samples[name]
        old = reference[a["author_sample"]]
        n = int(old["n_cells"])
        k = 26 + 4*i + 2*(rep-1)
        s = int(numbers[f"C{k}"])
        check(old["tissue"]==a["author_tissue"] and int(a["author_cells"])==n,name)
        gsm = by_sample[name,"RNA"]
        want = [name,organ,old["replicate"],a["author_sample"],lib[gsm]["stage"],gsm,
                by_sample[name,"ATAC"],numbers[f"C{k-1}"],s,n,s-n,a["author_RNA_UMI"]]
        check(list(r.values())==list(map(str,want)),name)
        count += n
        singles += s
        umi += int(a["author_RNA_UMI"])
    published = int(numbers[f"F{i+3}"])
    check(singles==fig[i]==int(numbers[f"E{i+3}"]),organ)
    check(list(organs[organ].values())==list(map(str,[organ,fig[i],count,fig[i]-count,
                                                        published,umi,published-umi])),organ)
check({k:int(v["paper_minus_author"]) for k,v in samples.items() if v["paper_minus_author"]!="0"}
      =={"Flag_Leaf_Rep1":1119,"Flag_Leaf_Rep2":50},"已知差额或输入版本有变化")
print("PASS  57B independent  ENA",len(ena),"libraries",len(lib),"organ totals",len(organs),
      "samples",len(samples),"Flag leaf 1119 + 50")
