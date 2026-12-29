"""独立复检 58A。用原始 AUC、样本来源表和第 26 步分组重建所有配对，不调用处理脚本。"""
from pathlib import Path
import re
import sys

import numpy as np
import pandas as pd

if len(sys.argv) != 2 or not re.fullmatch(r"[A-Za-z0-9_-]+", sys.argv[1]):
    sys.exit("用法 check_pairs.py 运行名")
root = Path("08_sample_audit")
out = root / "step58/pairs" / sys.argv[1]
mc = Path("03_expression/metacells/rice")
meta = pd.read_table(mc / "metacells.tsv", index_col="metacell_id")
auc = pd.read_csv("04_network/aucell/rice/auc.csv", index_col="Cell", float_precision="round_trip")
src = pd.read_table(root / "sources/rice/samples.tsv", index_col="sample")
assert meta.index.is_unique and auc.index.is_unique and set(meta.index) == set(auc.index)
assert auc.shape == (3522, 140) and np.isfinite(auc).all().all() and meta.n_cells.sum() == 115395
assert len(src) == 16 and src.RNA_GSM.is_unique and src.index.is_unique
assert set(src.index) == set(meta["sample"]) and (pd.crosstab(src.organ, src.replicate) == 1).all().all()
for c in ["organ", "replicate"]:
    assert np.array_equal(meta[c], src.loc[meta["sample"], c])

key = ["organ", "cell_type"]
g = meta.groupby(key + ["replicate", "sample"])
ref = pd.read_table(mc / "group_summary.tsv").set_index(g.keys).sort_index()
assert len(ref) == 112 and g.size().equals(ref.n_metacells) and g.n_cells.sum().equals(ref.n_cells)
auc = auc.loc[meta.index]
means = auc.groupby([meta[c] for c in key + ["replicate"]]).mean()
x, y = [means.xs(r, level="replicate") for r in ["Rep1", "Rep2"]]
assert x.index.equals(y.index) and len(x) == 56
active = auc.nunique() > 1
assert active.sum() == 139

def verify(file, expected):
    actual = pd.read_table(out / file).set_index(expected.index.names)
    assert actual.index.is_unique and set(actual.columns) == set(expected.columns), file
    pd.testing.assert_frame_equal(actual[expected.columns].sort_index(), expected.sort_index(),
                                  check_dtype=False, check_exact=False, rtol=1e-9, atol=2e-11, obj=file)

def corr(u, v, rank=True):
    u, v = [pd.Series(np.round(np.asarray(t), 10)) for t in (u, v)]
    if u.nunique() <= 1 or v.nunique() <= 1:
        return np.nan
    if rank:
        u, v = u.rank(), v.rank()
    return u.corr(v)

def profile(u, v):
    u, v = u[active], v[active]
    nz = (u != 0) | (v != 0)
    return dict(n_regulons=len(u), nonzero_either=nz.sum(), pearson=corr(u, v, False),
                spearman=corr(u, v), spearman_nonzero=corr(u[nz], v[nz]),
                mae=(u-v).abs().mean(), rmse=np.sqrt(((u-v)**2).mean()))

pairs, organs, regs = [], [], []
for (o, t), u in x.iterrows():
    v = y.loc[(o, t)]
    a, b = ref.loc[(o, t)].reset_index().sort_values("replicate").to_dict("records")
    pairs.append(dict(organ=o, cell_type=t, n_cells_Rep1=a["n_cells"], n_cells_Rep2=b["n_cells"],
                      n_metacells_Rep1=a["n_metacells"], n_metacells_Rep2=b["n_metacells"],
                      small=min(a["n_metacells"], b["n_metacells"]) < 3, samples_present=2,
                      is_unknown_cell_type="unknown" in t.lower(), sample1=a["sample"],
                      sample2=b["sample"], **profile(u, v)))
p = pd.DataFrame(pairs).set_index(key)
verify("pairs.tsv", p)
for o in meta.organ.unique():
    block = auc[meta.organ == o].groupby(meta.replicate).mean()
    for kind, u, v in [("metacell", block.loc["Rep1"], block.loc["Rep2"]),
                       ("cell_type", x.loc[o].mean(), y.loc[o].mean())]:
        organs.append(dict(organ=o, weighting=kind, types=len(x.loc[o]), **profile(u, v)))
verify("organs.tsv", pd.DataFrame(organs).set_index(["organ", "weighting"]))

keep = ~(p.small | p.is_unknown_cell_type)
dx, dy = [z - z.groupby(level="organ").transform("mean") for z in [x, y]]
for name, u in x.items():
    v = y[name]
    regs.append(dict(regulon=name, variable=active[name], positive_mc=(auc[name] > 0).sum(),
                     positive_pairs=((u > 0) & (v > 0)).sum(), pearson=corr(u, v, False),
                     spearman=corr(u, v), centered_spearman=corr(dx[name], dy[name]),
                     known_ge3_spearman=corr(u[keep], v[keep]), mae=(u-v).abs().mean()))
verify("regulons.tsv", pd.DataFrame(regs).set_index("regulon"))
long = pd.DataFrame(dict(auc1=x.stack(), auc2=y.stack(), delta_2_minus_1=(y-x).stack()))
long.index.names = key + ["regulon"]
verify("paired_auc.tsv", long)
print("PASS 58A independent  16 samples,", len(p), "pairs,", len(long), "paired AUCs, known_ge3", keep.sum())
