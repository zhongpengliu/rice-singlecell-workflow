"""57D 在两份旗叶 ARC 矩阵上核对已分配条形码。交换样本只作诊断，不改分组。"""
import re
import sys
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csc_matrix

if len(sys.argv)!=3 or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*",sys.argv[2]):
    sys.exit("用法  57d_flag_leaf.py 上游根目录 运行名")
atlas, run = Path(sys.argv[1]), sys.argv[2]
base = Path("08_sample_audit")
out = base / "flag_leaf" / run
if out.exists() or out.is_symlink():
    sys.exit(f"{out} 已存在，停止。")
names = ["Flag_Leaf_Rep1","Flag_Leaf_Rep2"]
cells = pd.read_csv("03_expression/single_cell/rice/cells.tsv",sep="\t")
flag = cells[cells.organ=="Flag_Leaf"].copy()
flow = pd.read_csv(base / "coverage" / run / "flow.tsv",sep="\t")
summary = flow[flow.organ=="Flag_Leaf"].copy().set_index("sample",verify_integrity=True)


def cores(ids):
    ids = pd.Series(ids, dtype="string")
    if ids.empty or not ids.str.fullmatch(r"[ACGT]{16}-[0-9]+").fillna(False).all():
        sys.exit("发现非标准条形码，停止。")
    prefix = pd.Index(ids.str[:16])
    if not prefix.is_unique:
        sys.exit("同一样本内的 16 位序列不唯一，不能按序列匹配。")
    return prefix


def compare(matrix_sample):
    folder = atlas / "results/cellranger_arc" / matrix_sample / "outs"
    with h5py.File(folder / "raw_feature_bc_matrix.h5","r") as h:
        g = h["matrix"]
        raw = g["barcodes"].asstr()[:]
        genes = g["features/feature_type"].asstr()[:] == "Gene Expression"
        matrix = csc_matrix((g["data"][:],g["indices"][:],g["indptr"][:]), shape=tuple(g["shape"][:]))
    with h5py.File(folder / "filtered_feature_bc_matrix.h5","r") as h:
        filtered = h["matrix/barcodes"].asstr()[:]
    raw_id, filtered_id = cores(raw), cores(filtered)
    if not genes.any() or len(raw) != matrix.shape[1] or not filtered_id.isin(raw_id).all():
        sys.exit("ARC 矩阵结构或条形码有误")
    for name in names:
        a = flag[flag["sample"]==name]
        seqs = cores(a.author_cell_id)
        hit = raw_id.get_indexer(seqs)
        ok = hit >= 0
        # 只计算命中的 RNA 列。原始矩阵还包含 ATAC 行，不能一起求和。
        rna = matrix[:,hit[ok]][genes,:]
        umi = np.asarray(rna.sum(axis=0)).ravel()
        n_genes = np.asarray((rna > 0).sum(axis=0)).ravel()
        exact = (umi == a.total_umi.to_numpy()[ok]) & (n_genes == a.n_genes.to_numpy()[ok])
        filtered_hits = int(seqs.isin(filtered_id).sum())
        if name==matrix_sample:
            if not (ok.all() and exact.all() and np.array_equal(raw[hit],a.barcode.to_numpy())
                    and len(a)==summary.loc[name,"author_cells"]):
                sys.exit(f"同一样本的原始矩阵与第 25 步不一致  {name}")
            summary.loc[name,"raw_matched"] = int(ok.sum())
            summary.loc[name,"filtered_matched"] = filtered_hits
            summary.loc[name,"raw_only"] = len(a) - filtered_hits
        yield dict(author_sample=name, matrix_sample=matrix_sample,
                   comparison="assigned" if name==matrix_sample else "swapped",
                   author_cells=len(a),raw_columns=len(raw),filtered_columns=len(filtered),
                   raw_matched=int(ok.sum()),filtered_matched=filtered_hits,
                   positive_RNA=int((umi>0).sum()),exact_UMI_and_genes=int(exact.sum()))


cross = pd.DataFrame(row for matrix in names for row in compare(matrix))
seqs = [set(cores(flag[flag["sample"]==s].author_cell_id)) for s in names]
summary[["raw_matched","filtered_matched","raw_only"]] = summary[
    ["raw_matched","filtered_matched","raw_only"]].astype(int)
out.mkdir(parents=True)
summary.to_csv(out / "trace.tsv",sep="\t",mode="x")
cross.to_csv(out / "cross_match.tsv",sep="\t",index=False,mode="x")
print(cross.to_string(index=False))
print("PASS  57D  两样本共享短条形码",len(seqs[0] & seqs[1]),
      "  论文减作者",int(summary.paper_minus_author.sum()),
      "  作者到 metacell 减少",int(summary.lost_after_author.sum()))
