"""59E1 独立复检。从第 26 步分组计数确定范围，逐组重算加权 RSS 和器官均值。"""
import numpy as np
import pandas as pd
from audit_tables import root, mc, read_auc, run_name, verify
from rss_math import reference, verify_scores

out = root / "sensitivity" / run_name()
a, m = read_auc()
base = pd.read_table("06_downstream/organ_activity/rice/organ_mean.tsv", index_col="id")
groups = pd.read_table(mc / "group_summary.tsv")
minimum = groups.groupby(["organ","cell_type"]).n_metacells.min()
counts = groups.set_index(["sample","cell_type"]).n_metacells
samples = groups.groupby("sample").n_metacells.sum()
sizes = groups.groupby("organ").n_metacells.sum()
ntypes = groups.groupby("sample").cell_type.nunique()
raw_keys = pd.MultiIndex.from_frame(m[["organ","cell_type"]])
large = minimum.loc[raw_keys].to_numpy() >= 3
known = ~m.cell_type.isin(["SP-unknown","Seed-unknown"])
nonflag = ~m["sample"].str.startswith("Flag_Leaf_")
six = m.organ.isin(["Root","SP","SAM","Culm","Leaf","Flag_Leaf"])
all_rows = m.n_cells > 0
use = dict(sample_equal=all_rows, type_equal=all_rows, no_flag=nonflag, known=known,
           min3=large, combined=large & known & nonflag, six_organs=six,
           six_Rep1=six & m["sample"].str.endswith("_Rep1"), six_Rep2=six & m["sample"].str.endswith("_Rep2"))
assert (~large).sum() == 12 and (~known).sum() == 57 and len(groups) == 112
settings, expected, means, selected = [], [], [], []
for name, include in use.items():
    x, b = m[include], a[include]
    weights = np.ones(len(x))
    if name == "sample_equal":
        weights = (x.organ.map(sizes) / 2 / x["sample"].map(samples)).to_numpy()
    if name == "type_equal":
        k = counts.loc[pd.MultiIndex.from_frame(x[["sample","cell_type"]])].to_numpy()
        weights = (x.organ.map(sizes) / 2 / x["sample"].map(ntypes)).to_numpy()/k
    expected.append(reference(b,x,name,weights))
    settings.append(dict(scenario=name, cells=x.n_cells.sum(), metacells=len(x),
                         samples=x["sample"].nunique(), organs=x.organ.nunique(),
                         cell_groups=x.cell_group.nunique(), organ_types=x.groupby(["organ","cell_type"]).ngroups,
                         zero_sum=(b.max()==0).sum()))
    if name in ("six_Rep1","six_Rep2"):
        continue
    if name == "type_equal":
        t = b.groupby([x.organ, x["sample"], x.cell_type]).mean().groupby(level=0).mean()
    elif name == "sample_equal":
        t = b.groupby([x.organ, x["sample"]]).mean().groupby(level=0).mean()
    else:
        t = b.groupby(x.organ).mean()
    for organ, row in t.iterrows():
        means.append(pd.DataFrame(dict(scenario=name, organ=organ, regulon=b.columns,
                                       mean_auc=row, change=row-base[organ])))
    sd = t.std(ddof=1)
    rank = sd.sort_index().where(sd > 0).rank(method="first",ascending=False)
    selected.append(pd.DataFrame(dict(scenario=name, regulon=sd.index, sd_organ=sd, rank=rank.reindex(sd.index))))

verify_scores(pd.read_table(out / "scores.tsv"), pd.concat(expected,ignore_index=True))
verify(out / "scenarios.tsv", pd.DataFrame(settings), ["scenario"])
verify(out / "organ_mean.tsv", pd.concat(means,ignore_index=True), ["scenario","organ","regulon"])
verify(out / "selection.tsv", pd.concat(selected,ignore_index=True), ["scenario","regulon"])
print("PASS 59E1 independent RSS", sum(map(len,expected)), "organ means",sum(map(len,means)), "scenarios",len(settings))
