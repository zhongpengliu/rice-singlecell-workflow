"""59D/E 独立 RSS 复检。直接算两种分布重叠部分的贡献，不用 R 或 philentropy。"""
import numpy as np
import pandas as pd

keys = ["grouping", "group", "regulon"]

def reference(a, m, name, w=None):
    assert a.index.equals(m.index) and len(m) > 0
    weights = np.ones(len(a)) if w is None else np.asarray(w, dtype=float)
    assert np.isfinite(weights).all() and (weights > 0).all()
    x = a.to_numpy() * weights[:, None]
    total = x.sum(axis=0)
    p = x / np.where(total > 0, total, 1)
    blocks = []
    for kind, col in [("organ", "organ"), ("cell_type", "cell_group")]:
        for label, idx in m.groupby(col).indices.items():
            # q 在组外为零。以 2 为底时 1-JSD 可写成以下两个 log1p 项的和。
            u = p[idx]
            q = weights[idx, None] / weights[idx].sum()
            v = u * np.log1p(q / np.where(u > 0, u, 1)) + q * np.log1p(u / q)
            score = v.sum(axis=0) / (2*np.log(2))
            score[total == 0] = np.nan
            block = pd.DataFrame(dict(scenario=name, grouping=kind, group=label,
                                      n_metacells=len(idx), regulon=a.columns,
                                      positive_mc=(u > 0).sum(axis=0), RSS=score))
            block = block.sort_values(["RSS", "regulon"], ascending=[False, True])
            block["rank"] = np.where(block.RSS.notna(), np.arange(len(block))+1, np.nan)
            blocks.append(block)
    return pd.concat(blocks, ignore_index=True)

def verify_scores(observed, expected):
    # 近零并列的末位名次可因浮点误差不同。核对全表、名次连续性和前 10 的确切身份。
    assert len(observed) == len(expected) and set(observed.columns) == set(expected.columns)
    for t in (observed, expected):
        assert not t.duplicated(["scenario"]+keys).any()
    ref = expected.set_index(["scenario"]+keys).sort_index()
    got = observed.set_index(["scenario"]+keys).sort_index()
    pd.testing.assert_frame_equal(got[["n_metacells","positive_mc","RSS"]],
                                  ref[["n_metacells","positive_mc","RSS"]],
                                  check_exact=False, rtol=0, atol=1e-9)
    assert got["rank"].isna().equals(ref["rank"].isna())
    by_rank = ["scenario","grouping","group","rank"]
    ranked_ref = expected.dropna(subset=["rank"]).set_index(by_rank).sort_index()
    ranked_obs = observed.dropna(subset=["rank"]).set_index(by_rank).sort_index()
    assert ranked_ref.index.equals(ranked_obs.index)
    np.testing.assert_allclose(ranked_ref.RSS, ranked_obs.RSS, rtol=0, atol=1e-9)
    for _, group in observed.groupby(["scenario","grouping","group"]):
        ranked = group.dropna(subset=["rank"]).sort_values("rank")
        assert np.array_equal(ranked["rank"], np.arange(1,len(ranked)+1))
        assert (np.diff(ranked.RSS) <= 1e-10).all() and len(ranked) >= 11
        assert ranked.RSS.iloc[4] - ranked.RSS.iloc[5] > 1e-10
        assert ranked.RSS.iloc[9] - ranked.RSS.iloc[10] > 1e-10
    for k in [1,5,10]:
        assert got.index[got["rank"]<=k].equals(ref.index[ref["rank"]<=k])

def comparisons(a,b):
    joined = a.merge(b, on=keys, suffixes=("_l","_r"), validate="one_to_one")
    records = []
    for (kind,label), g in joined.groupby(["grouping","group"]):
        assert len(g) == 140
        z = g.dropna(subset=["RSS_l","RSS_r"])
        left = z.RSS_l.round(10).rank()
        right = z.RSS_r.round(10).rank()
        overlap = lambda k: len(set(g.regulon[g.rank_l <= k]) & set(g.regulon[g.rank_r <= k]))
        records.append(dict(left=g.scenario_l.iloc[0], right=g.scenario_r.iloc[0], grouping=kind,
                            group=label, n_left=g.n_metacells_l.iloc[0], n_right=g.n_metacells_r.iloc[0],
                            comparable=len(z), spearman=left.corr(right), same_top1=overlap(1)==1,
                            common_top5=overlap(5), common_top10=overlap(10)))
    return pd.DataFrame(records)
