"""59B 补充核查。保留作者原标签，对分蘖芽、种子、根部做条码对应和交叉对照。"""
from pathlib import Path
import re
import sys

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csc_matrix
from scipy.stats import spearmanr

if len(sys.argv) != 3 or not re.fullmatch(r"[A-Za-z0-9_-]+", sys.argv[2]):
    sys.exit("用法 59b_origin.py 上游项目根目录 运行名")
atlas = Path(sys.argv[1]) / "results"
out = Path("08_sample_audit/step59/origins") / sys.argv[2]
if out.exists() or out.is_symlink():
    sys.exit(f"{out} 已存在，停止。")
meta = pd.read_csv(atlas / "analysis_2026/step13_author_cells_arc_raw/author_cell_annotations.csv")
cells = pd.read_table("03_expression/single_cell/rice/cells.tsv")
ref = meta.set_index("author_cell_id", verify_integrity=True).loc[cells.author_cell_id]
assert len(ref) == len(meta) == 115395 and cells.author_cell_id.is_unique
for col in ["sample", "author_sample", "cell_type"]:
    assert np.array_equal(ref[col], cells[col])
assert cells.author_cell_id.str.fullmatch(r"[ACGT]{16}-[0-9]+").all()
assert (cells.barcode == cells.author_cell_id.str[:16]+"-1").all()
cells["author_umi"] = ref.author_nCount_RNA.to_numpy()
cells["suffix"] = cells.author_cell_id.str.split("-").str[-1]

# 逐器官检查是否共用后缀，以及各类型人数与按总样本比例四舍五入的结果有多接近。
origin = []
for organ, d in cells.groupby("organ"):
    tab = pd.crosstab(d.cell_type, d.replicate)
    expected = tab.sum(axis=1) * tab.Rep1.sum() / len(d)
    suffix = d.groupby("replicate").suffix.unique()
    assert len(suffix) == 2 and all(len(v) == 1 for v in suffix)
    origin.append(dict(organ=organ, types=len(tab), suffix1=suffix.Rep1[0], suffix2=suffix.Rep2[0],
                       rounded_matches=(tab.Rep1 == np.rint(expected)).sum(),
                       max_count_deviation=abs(tab.Rep1-expected).max()))

# 同一器官内分别匹配两份 ARC，按原始 RNA 计数核对。交叉比较不改变样本归属。
rows = []
for organ in ["Tiller_Bud", "Spikelet", "Root"]:
    sub = cells[cells.organ == organ]
    for name in sorted(sub["sample"].unique()):
        folder = atlas / "cellranger_arc" / name / "outs"
        with h5py.File(folder / "raw_feature_bc_matrix.h5") as h:
            g = h["matrix"]
            barcodes = pd.Index(g["barcodes"].asstr()[:])
            genes = g["features/feature_type"].asstr()[:] == "Gene Expression"
            matrix = csc_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=g["shape"][:])
        with h5py.File(folder / "filtered_feature_bc_matrix.h5") as h:
            filtered = pd.Index(h["matrix/barcodes"].asstr()[:])
        assert barcodes.is_unique and filtered.is_unique and filtered.isin(barcodes).all() and genes.any()
        for sample, x in sub.groupby("sample"):
            pos = barcodes.get_indexer(x.barcode)
            hit = pos >= 0
            rna = matrix[:, pos[hit]][genes, :]
            umi = np.asarray(rna.sum(axis=0)).ravel()
            detected = np.asarray((rna > 0).sum(axis=0)).ravel()
            n_exact = ((umi == x.total_umi.to_numpy()[hit]) & (detected == x.n_genes.to_numpy()[hit])).sum()
            if sample == name:
                assert hit.all() and n_exact == len(x)
            # 短条码只命中部分细胞时不比较整份样本的 UMI 相关。
            rho = spearmanr(umi, x.author_umi.to_numpy())[0] if hit.all() else np.nan
            rows.append(dict(sample=sample, matrix_sample=name, assigned=sample == name, cells=len(x),
                             raw_hits=hit.sum(), filtered_hits=x.barcode.isin(filtered).sum(),
                             exact_umi_genes=n_exact, author_umi_rho=rho))
        del matrix

out.mkdir(parents=True)
pd.DataFrame(origin).to_csv(out / "origin.tsv", sep="\t", index=False, mode="x")
pd.DataFrame(rows).to_csv(out / "cross.tsv", sep="\t", index=False, mode="x", na_rep="NA")
print("PASS 59B origin", len(origin), "organs,", len(rows), "ARC comparisons")
