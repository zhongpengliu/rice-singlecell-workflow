"""57D 只读复检。逐行读 ARC 的 Matrix Market 文本，独立于 HDF5 和处理脚本。"""
import csv
import gzip
import re
import sys
from collections import Counter
from pathlib import Path
import pandas as pd

if len(sys.argv)!=3 or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*",sys.argv[2]):
    sys.exit("用法  check_flag_leaf.py 上游根目录 运行名")
atlas, run = Path(sys.argv[1]), sys.argv[2]
base = Path("08_sample_audit")
out = base / "flag_leaf" / run
samples = ["Flag_Leaf_Rep1","Flag_Leaf_Rep2"]


def check(test, text):
    if not test:
        sys.exit("FAIL  "+text)


def records(file, sep="\t"):
    with file.open(encoding="utf-8-sig") as h:
        yield from csv.DictReader(h,delimiter=sep)


def prefixes(path):
    with gzip.open(path / "barcodes.tsv.gz","rt") as h:
        codes = [s.strip().split("-")[0] for s in h]
    check(len(codes)==len(set(codes)) and all(len(s)==16 for s in codes),str(path))
    return codes


def read_arc(sample, wanted):
    root = atlas / "results/cellranger_arc" / sample / "outs"
    raw = root / "raw_feature_bc_matrix"
    codes = prefixes(raw)
    keep = {str(j).encode():s for j,s in enumerate(codes,1) if s in wanted}
    filtered = set(prefixes(root / "filtered_feature_bc_matrix"))
    with gzip.open(raw / "features.tsv.gz","rt") as h:
        features = [row[2]=="Gene Expression" for row in csv.reader(h,delimiter="\t")]
    # 每个细胞仅累计 RNA。列号从 1 开始，缺失条码和零 UMI 分开。
    umi, genes = Counter(), Counter()
    with gzip.open(raw / "matrix.mtx.gz","rb") as h:
        shape = next(line for line in h if not line.startswith(b"%"))
        nr,nc,nnz = map(int,shape.split())
        check((nr,nc)==(len(features),len(codes)),sample+" 矩阵维度")
        for index,line in enumerate(h,1):
            i,j,v = line.split()
            if j in keep and features[int(i)-1] and int(v)>0:
                umi[keep[j]] += int(v)
                genes[keep[j]] += 1
        check(index==nnz, sample+" 非零记录行数")
    return len(codes),set(keep.values()),filtered,umi,genes


original = atlas / "results/analysis_2026/step13_author_cells_arc_raw/author_cell_annotations.csv"
orig = {s:{} for s in samples}
for row in records(original,","):
    name = row["sample"]
    if name in orig:
        k = row["author_cell_id"].split("-")[0]
        check(k not in orig[name] and row["barcode"]==row["author_cell_id"],name+" 原条码")
        orig[name][k] = int(row["author_nCount_RNA"])
now = {s:{} for s in samples}
for row in records(Path("03_expression/single_cell/rice/cells.tsv")):
    name = row["sample"]
    if name in now:
        k = row["barcode"].split("-")[0]
        check(k not in now[name] and k==row["author_cell_id"].split("-")[0],name+" 第 25 步条码")
        now[name][k] = (int(row["total_umi"]),int(row["n_genes"]))
for name in samples:
    check(now[name].keys()==orig[name].keys(),name+" 细胞对应")

trace = list(records(out/"trace.tsv"))
cross = list(records(out/"cross_match.tsv"))
flow = {r["sample"]:r for r in records(base/"coverage"/run/"flow.tsv")}
check(len(trace)==2 and len(cross)==4,"输出行数")
keys = set(orig[samples[0]]) | set(orig[samples[1]])
for matrix in samples:
    total,raw,filtered,umi,genes = read_arc(matrix,keys)
    for name in samples:
        found = sorted(orig[name].keys() & raw)
        n_filtered = len(orig[name].keys() & filtered)
        exact = sum(now[name][s]==(umi[s],genes[s]) for s in found)
        row, = [r for r in cross if (r["author_sample"],r["matrix_sample"])==(name,matrix)]
        mode = "assigned" if name==matrix else "swapped"
        observed = [name,matrix,mode,len(orig[name]),total,len(filtered),len(found),n_filtered,
                    sum(umi[s]>0 for s in found),exact]
        check(list(row.values())==list(map(str,observed)),name+" × "+matrix)
        if name==matrix:
            t, = [r for r in trace if r["sample"]==name]
            expected = dict(flow[name],raw_matched=str(len(found)),filtered_matched=str(n_filtered),
                            raw_only=str(len(found)-n_filtered))
            check(t==expected and exact==len(orig[name]),name+" 明细")
        # 辅助诊断。比较作者 UMI 与 ARC 重计数的秩，仅限两边存在的条码。
        x = pd.Series([orig[name][s] for s in found]).rank()
        y = pd.Series([umi[s] for s in found]).rank()
        print(name,matrix,mode,"n",len(found),"UMI Spearman",round(x.corr(y),5),flush=True)
print("PASS  57D independent  shared",sum(map(len,orig.values()))-len(keys),
      "cross",len(cross),"trace",len(trace))
