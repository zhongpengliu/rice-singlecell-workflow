"""59E2 独立复检。以第 39 步原 Top10 为主键，直接从每个对照的全榜复核去向。"""
import numpy as np
import pandas as pd
from audit_tables import root, run_name, verify
from rss_math import keys, comparisons

run = run_name()
out = root / "review" / run
rss = pd.read_table(root / "rss" / run / "scores.tsv")
tests = pd.read_table(root / "sensitivity" / run / "scores.tsv")
all_rows = pd.concat([rss,tests],ignore_index=True)
assert not all_rows.duplicated(["scenario"]+keys).any()
tables = dict(tuple(all_rows.groupby("scenario")))
main = ["Rep1","Rep2","sample_equal","type_equal","no_flag","known","min3","combined"]
other = ["six_organs","six_Rep1","six_Rep2"]
assert set(tables) == set(main + other + ["full"])
original = pd.read_table("06_downstream/rss/rice/rss_ranks.tsv")
top = original[original["rank"]<=10][keys+["rank","RSS"]].set_index(keys)
wide = all_rows.pivot(index=keys,columns="scenario",values="rank").reindex(top.index)
assert len(top) == 390 and (top["rank"] == wide.full).all()
for s in main + other:
    top["rank_"+s] = wide[s]
top["n_available"] = wide[main].count(axis=1)
ok = top.n_available == len(main)
for k in [5,10]:
    eligible = ok & (top["rank"] <= k)
    top["kept"+str(k)] = wide[main].le(k).all(axis=1).where(eligible)
verify(out / "top10.tsv", top.reset_index(), keys)

groups = []
for (kind, label), g in top.groupby(level=["grouping","group"]):
    row = dict(grouping=kind, group=label)
    assert len(g) == 10
    for k in [5,10]:
        short = g[g["rank"]<=k]
        keep = short["kept"+str(k)].dropna()
        row["both"+str(k)] = ((short.rank_Rep1<=k) & (short.rank_Rep2<=k)).sum()
        row["evaluable"+str(k)] = len(keep)
        row["kept"+str(k)] = keep.sum() if len(keep) else np.nan
    groups.append(row)
verify(out / "by_group.tsv", pd.DataFrame(groups), ["grouping","group"])

picks = pd.read_table(root / "sensitivity" / run / "selection.tsv")
ref = pd.read_table("06_downstream/organ_activity/rice/organ_mean.tsv", index_col="id")
sd = ref.std(axis=1, ddof=1)
contrasts, summary = [], []
for name in main[2:] + ["six_organs"]:
    t = tables[name]
    p = picks[picks.scenario == name]
    contrasts.append(comparisons(tables["full"], t))
    row = dict(scenario=name, groups=t.groupby(["grouping", "group"]).ngroups)
    for k in [6,30]:
        row["top"+str(k)] = len(set(sd.nlargest(k).index) & set(p.loc[p["rank"]<=k,"regulon"]))
    for k, field in [(1,"same_top1"), (5,"common_top5"), (10,"common_top10")]:
        lhs = original[original["rank"]<=k].set_index(keys)
        rhs = t[t["rank"]<=k].set_index(keys)
        row[field] = len(lhs.index.intersection(rhs.index))
    summary.append(row)
contrasts.append(comparisons(tables["six_Rep1"], tables["six_Rep2"]))
verify(out / "overlap.tsv", pd.concat(contrasts), ["left","right","grouping","group"])
verify(out / "summary.tsv", pd.DataFrame(summary), ["scenario"])
print("PASS 59E2 independent",len(top),"original entries,",ok.sum(),"evaluable,",top.kept10.sum(),"retained")
