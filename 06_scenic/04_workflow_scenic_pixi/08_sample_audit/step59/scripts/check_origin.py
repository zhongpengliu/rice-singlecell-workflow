"""59B 来源复检。用上游保留名单和 ARC Matrix Market 文本，不读取处理用的 HDF5。"""
from pathlib import Path
import gzip
import re
import sys

import numpy as np
import pandas as pd
from audit_tables import root, verify

if len(sys.argv) != 3 or not re.fullmatch(r"[A-Za-z0-9_-]+", sys.argv[2]):
    sys.exit("用法 check_origin.py 上游项目根目录 运行名")
atlas = Path(sys.argv[1]) / "results"
out = root / "origins" / sys.argv[2]
d = pd.read_csv(atlas / "analysis_2026/step13_author_cells_arc_raw/retained_cell_annotations.csv")
assert d.cell_id.is_unique and d.author_cell_id.is_unique and len(d) == 115395
d["organ"] = d["sample"].str.rsplit("_", n=1).str[0]
d["suffix"] = d.author_cell_id.str.extract(r"-(\d+)$").astype(int)
assert (d.author_cell_id.str[:16] == d.barcode.str[:16]).all()
origins = []
for o, block in d.groupby("organ"):
    a, b = [block[block.replicate == r] for r in ("Rep1", "Rep2")]
    assert a.suffix.nunique() == b.suffix.nunique() == 1
    p = a.cell_type.value_counts()
    q = b.cell_type.value_counts()
    assert set(p.index) == set(q.index)
    # 以 Rep2 为参照重算，绝对偏差应和 Rep1 相同。
    diff = abs(q - (p+q) * len(b) / len(block))
    assert not (diff == 0.5).any()
    origins.append(dict(organ=o, types=len(p), suffix1=a.suffix.iloc[0], suffix2=b.suffix.iloc[0],
                        rounded_matches=(diff < 0.5).sum(), max_count_deviation=diff.max()))
verify(out / "origin.tsv", pd.DataFrame(origins), ["organ"])

def read_counts(name):
    folder = atlas / "cellranger_arc" / name / "outs"
    raw = folder / "raw_feature_bc_matrix"
    codes = pd.Index(pd.read_table(raw / "barcodes.tsv.gz", header=None)[0])
    filtered = pd.Index(pd.read_table(folder / "filtered_feature_bc_matrix/barcodes.tsv.gz", header=None)[0])
    assert codes.is_unique and filtered.is_unique and filtered.isin(codes).all()
    gene = pd.read_table(raw / "features.tsv.gz", header=None, usecols=[2])[2].to_numpy() == "Gene Expression"
    sums = np.zeros(len(codes))
    detected = np.zeros(len(codes))
    total = 0
    with gzip.open(raw / "matrix.mtx.gz", "rb") as f:
        nr, nc, nnz = map(int, next(line for line in f if not line.startswith(b"%")).split())
        assert (nr, nc) == (len(gene), len(codes))
        for part in pd.read_csv(f, sep=" ", header=None, names=["row","col","value"], chunksize=500000):
            total += len(part)
            assert part.row.between(1,nr).all() and part.col.between(1,nc).all() and (part.value > 0).all()
            rna = part[gene[part.row - 1]]
            sums += np.bincount(rna.col - 1, weights=rna.value, minlength=nc)
            detected += np.bincount(rna.col - 1, minlength=nc)
    assert total == nnz
    return pd.DataFrame(dict(umi=sums, genes=detected), index=codes), filtered

records = []
for organ in ["Tiller_Bud", "Spikelet", "Root"]:
    groups = d[d.organ == organ].groupby("sample")
    for matrix in groups.groups:
        raw, filtered = read_counts(matrix)
        for sample, x in groups:
            hit = x.join(raw, on="barcode")
            exact = (hit.umi == hit.nCount_RNA) & (hit.genes == hit.nFeature_RNA)
            if sample == matrix:
                assert exact.all()
            rho = hit.umi.rank().corr(hit.author_nCount_RNA.rank()) if hit.umi.notna().all() else np.nan
            records.append(dict(sample=sample, matrix_sample=matrix, assigned=sample==matrix, cells=len(x),
                                raw_hits=hit.umi.count(), filtered_hits=x.barcode.isin(filtered).sum(),
                                exact_umi_genes=exact.sum(), author_umi_rho=rho))
        print("Checked", matrix, flush=True)
verify(out / "cross.tsv", pd.DataFrame(records), ["sample","matrix_sample"])
print("PASS 59B independent origin", len(origins), "organs,", len(records), "ARC comparisons")
