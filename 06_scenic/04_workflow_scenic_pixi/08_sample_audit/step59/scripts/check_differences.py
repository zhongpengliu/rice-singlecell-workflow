"""59B 独立复检。用第 26 步分组计数求份额，以分布重叠面积和熵复算 TV 与 JSD。"""
import numpy as np
import pandas as pd
from audit_tables import root, mc, run_name, verify

out = root / "differences" / run_name()
g = pd.read_table(mc / "group_summary.tsv")
assert len(g) == 112 and set(g.replicate) == {"Rep1", "Rep2"}
assert not g.duplicated(["organ","replicate","cell_type"]).any()

def entropy(v):
    return -(v * np.log2(v)).sum()

details, totals = [], []
for organ, sub in g.groupby("organ"):
    part = pd.DataFrame(index=sorted(sub.cell_type.unique()))
    info = dict(organ=organ, types=len(part))
    for kind, field in [("cell", "n_cells"), ("mc", "n_metacells")]:
        table = sub.pivot(index="cell_type", columns="replicate", values=field)
        assert (table > 0).all().all()
        p, q = (table / table.sum()).to_numpy().T
        part[kind+"_share1"], part[kind+"_share2"] = p, q
        diff = 100*(q-p)
        part[kind+"_change_pp"] = diff
        info[kind+"_tv"] = 1 - np.minimum(p, q).sum()
        info[kind+"_jsd"] = entropy((p+q)/2) - (entropy(p)+entropy(q))/2
        j = np.argmax(abs(diff))
        info["largest_"+kind+"_type"] = table.index[j]
        info[kind+"_change_pp"] = diff[j]
    details.append(part.assign(organ=organ, cell_type=part.index))
    totals.append(info)
verify(out / "by_type.tsv", pd.concat(details), ["organ","cell_type"])
verify(out / "by_organ.tsv", pd.DataFrame(totals), ["organ"])
print("PASS 59B independent 56 matched pairs,", len(totals), "organ contrasts")
