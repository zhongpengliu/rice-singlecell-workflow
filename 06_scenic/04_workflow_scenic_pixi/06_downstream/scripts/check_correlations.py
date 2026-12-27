"""第 43 步。用 NumPy 和 SciPy 分块计算相关性、检测数与双侧名义 P 值。"""
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.stats import rankdata, t

if len(sys.argv) != 6:
    sys.exit("用法：check_correlations.py expression.loom auc.csv metacells.tsv tf_target.tsv 输出目录")
loom, auc, metadata, edges, out = map(Path, sys.argv[1:])
a = pd.read_csv(auc, dtype={"Cell": str}, keep_default_na=False).set_index("Cell")
meta = pd.read_csv(metadata, sep="\t", dtype=str, keep_default_na=False)
pairs = pd.read_csv(edges, sep="\t")
seen = pd.read_csv(out / "correlations.tsv", sep="\t")
pd.testing.assert_frame_equal(pairs, seen[list(pairs)], check_dtype=False, rtol=1e-10, atol=1e-12)
constant = set(a.columns[a.nunique() == 1])
if not np.array_equal(seen.constant_activity, pairs.regulon.isin(constant)):
    sys.exit("恒定活性标记不符。")
with h5py.File(loom, "r") as h:
    ids = h["row_attrs/Gene"].asstr()[:].tolist()
    cells = h["col_attrs/CellID"].asstr()[:].tolist()
    matrix = h["matrix"][:].astype(np.float64, copy=False)
if (len(set(ids)) != len(ids) or len(set(cells)) != len(cells) or cells != list(a.index) or set(cells) != set(meta.metacell_id)
        or meta.metacell_id.duplicated().any() or matrix.shape != (len(ids), len(cells))):
    sys.exit("表达、注释与 AUC 的编号不符。")
pos = {g: i for i, g in enumerate(ids)}
n = len(cells)


def coefficient(x, y):
    x = x - x.mean(axis=1, keepdims=True)
    y = y - y.mean(axis=1, keepdims=True)
    denom = np.sqrt((x*x).sum(axis=1) * (y*y).sum(axis=1))
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.clip((x*y).sum(axis=1) / denom, -1, 1)
        p = 2 * t.sf(abs(r) * np.sqrt((n - 2) / (1 - r*r)), df=n - 2)
    return r, p


for first in range(0, len(pairs), 128):
    part = seen.iloc[first:first + 128]
    x = matrix[[pos[g] for g in part.TF]]
    y = matrix[[pos[g] for g in part.target]]
    r, p = coefficient(x, y)
    rho, q = coefficient(rankdata(x, axis=1), rankdata(y, axis=1))
    skip = (np.ptp(x, axis=1) == 0) | (np.ptp(y, axis=1) == 0) | (n < 10)
    r[skip] = p[skip] = rho[skip] = q[skip] = np.nan
    values = dict(n=n, tf_detected=(x > 0).sum(axis=1), target_detected=(y > 0).sum(axis=1),
                  mean_tf=x.mean(axis=1), mean_target=y.mean(axis=1),
                  pearson=r, pearson_p=p, spearman=rho, spearman_p=q)
    for name, expected in values.items():
        if not np.allclose(part[name], expected, rtol=1e-8, atol=1e-10, equal_nan=True):
            sys.exit(f"第 {first + 1} 行起的块内 {name} 不符。")

eligible = (seen.TF != seen.target) & ~seen.constant_activity & seen.pearson.notna() & seen.spearman.notna()
ranked = pd.read_csv(out / "ranked.tsv", sep="\t")
want = seen.loc[eligible].sort_values(["pearson", "TF", "target"], ascending=[False, True, True])
pd.testing.assert_frame_equal(want.reset_index(drop=True), ranked, check_dtype=False, rtol=1e-10, atol=1e-12)
print(f"PASS  43  members {len(pairs)}  ranked {len(ranked)}  constant_regulons {len(constant)}")
