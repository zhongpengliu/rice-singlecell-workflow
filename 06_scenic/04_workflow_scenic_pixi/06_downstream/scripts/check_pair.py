"""第 44 步。独立读取 Loom 两行，核对每个点、分组、调控子身份与相关性。"""
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

if len(sys.argv) != 7:
    sys.exit("用法：check_pair.py expression.loom metacells.tsv tf_target.tsv TF target 输出目录")
loom, meta, edge, tf, gene, folder = sys.argv[1:]
out = Path(folder)
labels = pd.read_csv(meta, sep="\t", dtype=str, keep_default_na=False).set_index("metacell_id")
pairs = pd.read_csv(edge, sep="\t")
hit = pairs[(pairs.TF == tf) & (pairs.target == gene)]
with h5py.File(loom, "r") as h:
    genes = h["row_attrs/Gene"].asstr()[:].tolist()
    cells = h["col_attrs/CellID"].asstr()[:].tolist()
    x, y = (h["matrix"][genes.index(g), :] for g in [tf, gene])
points = pd.read_csv(out / "points.tsv", sep="\t", dtype={"metacell_id": str, "organ": str}, keep_default_na=False)
by = pd.read_csv(out / "by_organ.tsv", sep="\t", dtype={"organ": str}, keep_default_na=False,
                 na_values={k: ["NA"] for k in ["importance", "pearson", "pearson_p", "spearman", "spearman_p"]})
if tf == gene or set(cells) != set(labels.index) or not labels.index.is_unique or len(hit) > 1:
    sys.exit("输入标识重复或不匹配。")
organ = labels.loc[cells, "organ"].to_numpy()
if (points.metacell_id.tolist() != cells or not np.array_equal(points.organ, organ)
        or not np.allclose(points.tf_expr, x, rtol=0, atol=1e-12)
        or not np.allclose(points.target_expr, y, rtol=0, atol=1e-12)):
    sys.exit("作图数据和原始表达不一致。")
if not by.organ.is_unique or set(by.organ) != set(organ) | {"Overall"}:
    sys.exit("器官行不完整。")
weight = hit.importance.iloc[0] if len(hit) else np.nan
for row in by.itertuples(index=False):
    take = np.ones(len(x), bool) if row.organ == "Overall" else organ == row.organ
    a, b = x[take], y[take]
    status = "TOO_FEW" if len(a) < 3 else ("ZERO_VARIANCE" if min(np.ptp(a), np.ptp(b)) == 0 else "OK")
    expected = [*pearsonr(a, b), *spearmanr(a, b)] if status == "OK" else [np.nan] * 4
    obs = [row.pearson, row.pearson_p, row.spearman, row.spearman_p]
    if (row.TF != tf or row.target != gene or row.in_regulon != bool(len(hit)) or row.status != status
            or row.n != len(a) or row.tf_detected != (a > 0).sum() or row.target_detected != (b > 0).sum()
            or not np.allclose([row.mean_tf, row.mean_target, row.importance] + obs,
                                [a.mean(), b.mean(), weight] + expected, rtol=1e-8, atol=1e-10, equal_nan=True)):
        sys.exit(f"分组、成员或相关性不一致 {row.organ}")
for name in ("overall", "by_organ"):
    for kind, prefix in (("pdf", b"%PDF"), ("png", b"\x89PNG")):
        path = out / f"{name}.{kind}"
        if path.stat().st_size < 1000 or not path.read_bytes().startswith(prefix):
            sys.exit(f"图件异常 {path}")
print(f"PASS  44  {tf}  {gene}  rows {len(cells)}  organs {len(by)-1}  in_regulon {bool(len(hit))}")
