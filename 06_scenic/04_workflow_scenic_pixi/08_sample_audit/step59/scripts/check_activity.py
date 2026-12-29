"""59C 独立复检。读原始 AUC，以第 58 步分组均值和第 26 步计数交叉核对。"""
import numpy as np
import pandas as pd
from audit_tables import root, mc, run_name, read_auc, verify

out = root / "activity" / run_name()
auc, meta = read_auc()
groups = pd.read_table(mc / "group_summary.tsv")
p = pd.read_table("08_sample_audit/step58/pairs/rice/paired_auc.tsv")
ref = pd.read_table("06_downstream/organ_activity/rice/organ_mean.tsv", index_col="id")
top = pd.read_table("06_downstream/organ_activity/rice/top_z.tsv", index_col="id")
assert list(ref.index) == list(auc) and set(ref) == set(meta.organ) and len(p) == 7840
assert len(groups) == 112 and not p.duplicated(["organ","cell_type","regulon"]).any()
active = auc.nunique() > 1
details, results = [], []
for o in ref:
    sub = meta[meta.organ == o]
    a = auc.loc[sub.index]
    one, two = [a.loc[sub.replicate == r].mean() for r in ["Rep1","Rep2"]]
    mu = [p[p.organ == o].pivot(index="cell_type", columns="regulon", values=c)[auc.columns]
          for c in ["auc1","auc2"]]
    n = groups[groups.organ == o].pivot(index="cell_type", columns="replicate", values="n_metacells")
    weights = n / n.sum()
    # 交换组成后预测两份均值。分两条路径计算组成贡献，再取平均。
    alt1 = weights.Rep2 @ mu[0]
    alt2 = weights.Rep1 @ mu[1]
    mix = ((alt1-one) + (two-alt2))/2
    inside = ((alt2-one) + (two-alt1))/2
    balanced = a.groupby([sub.replicate, sub.cell_type]).mean().groupby(level=0).mean()
    avg = a.groupby(sub.replicate).mean().mean()
    raw = a.mean()
    np.testing.assert_allclose(raw, ref[o], atol=1e-12, rtol=0)
    np.testing.assert_allclose(mu[0].mean(), balanced.loc["Rep1"], atol=1e-12, rtol=0)
    np.testing.assert_allclose(mu[1].mean(), balanced.loc["Rep2"], atol=1e-12, rtol=0)
    d = pd.DataFrame(dict(organ=o, regulon=auc.columns, variable=active, metacell=raw, sample_equal=avg,
                          type_equal=balanced.mean(), rep1=one, rep2=two, rep2_minus_rep1=two-one,
                          composition_part=mix, within_type_part=inside, type_equal_rep1=mu[0].mean(),
                          type_equal_rep2=mu[1].mean()))
    details.append(d)
    mae = lambda v: v[active].abs().mean()
    results.append(dict(organ=o, n_regulons=active.sum(), sample_minus_original_mae=mae(avg-raw),
                        type_minus_original_mae=mae(balanced.mean()-raw), rep_gap_mae=mae(two-one),
                        type_equal_gap_mae=mae(mu[1].mean()-mu[0].mean()), composition_mae=mae(mix),
                        within_type_mae=mae(inside)))

d = pd.concat(details, ignore_index=True)
verify(out / "activity.tsv", d, ["organ","regulon"])
verify(out / "by_organ.tsv", pd.DataFrame(results), ["organ"])
selection = []
for method in ["metacell","sample_equal","type_equal"]:
    m = d.pivot(index="regulon", columns="organ", values=method)[ref.columns]
    sd = m.std(axis=1, ddof=1)
    ranks = sd.where(sd > 0).rank(ascending=False, method="first")
    if method == "metacell":
        assert list(top.index) == list(ranks.nsmallest(30).index)
        z = m.sub(m.mean(axis=1), axis=0).div(sd, axis=0)
        np.testing.assert_allclose(top, z.loc[top.index], atol=1e-9, rtol=0)
    selection.append(pd.DataFrame(dict(method=method, regulon=m.index, sd_organ=sd, rank=ranks)))
verify(out / "selection.tsv", pd.concat(selection, ignore_index=True), ["method","regulon"])
print("PASS 59C independent 1120 means, decomposition, step 35 top 30 and 420 selection rows")
