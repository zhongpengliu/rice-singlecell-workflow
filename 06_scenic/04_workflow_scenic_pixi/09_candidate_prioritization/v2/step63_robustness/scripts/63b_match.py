"""63B。同一 TF 内按靶基因表达量、检出率和可比较机会分层，先匹配，不读命中结果。
从项目根目录运行 63b_match.py rice。先看 matching/rice/by_tf.tsv 和 balance.tsv。
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

if len(sys.argv) != 2 or not re.fullmatch("[A-Za-z0-9][A-Za-z0-9_-]*", sys.argv[1]):
    sys.exit("用法  63b_match.py rice")
root = Path("09_candidate_prioritization/v2")
here = root/"step63_robustness"
out = here/"matching"/sys.argv[1]
if out.exists() or out.is_symlink() or out.parent.is_symlink():
    sys.exit(f"{out} 已存在或指向链接，请复检原结果或更换运行名。")


def require(ok, label):
    if not ok:
        sys.exit("请核对 " + label)


ids = ["review_order", "priority", "TF", "target", "binding"]
a = pd.read_table(here/"sensitivity"/sys.argv[1]/"all_edges.tsv",
                  usecols=ids+["eligible_10", "eligible_15", "eligible_20"])
x = pd.read_table(root/"step62_expression_support/review"/sys.argv[1]/"all_edges.tsv",
                  usecols=ids+["mean_target", "target_pct", "cell_type_comparable"])
focus = x.binding.eq("P1_ALL_96")
tfs = sorted(x.loc[focus, "TF"].unique())
require(x[ids].equals(a[ids]) and len(x) == 19424 and not x.duplicated(["TF", "target"]).any()
        and np.array_equal(x.review_order, np.arange(1, 19425)) and focus.sum() == 187 and len(tfs) == 7,
        "两步的主键、顺序及重点集合")
require((a.eligible_10 == x.cell_type_comparable).all() and (a.eligible_10 >= a.eligible_15).all()
        and (a.eligible_15 >= a.eligible_20).all() and (a.eligible_20 >= 0).all()
        and x.target_pct.between(0, 100).all() and np.isfinite(x.mean_target).all()
        and (x.mean_target > 0).all(), "表达量、检出率和可比组数")
same_tf = x.TF.isin(tfs)
repeated = x.loc[same_tf, "target"]
shared = x.target.isin(repeated[repeated.duplicated()])
# 每行依次为设计、每份样本最少 metacell 数、log2 均值箱宽、检出率箱宽、可比组数箱宽。
designs = [("MAIN10", 10, 1, 10, 5), ("MAIN15", 15, 1, 10, 5), ("MAIN20", 20, 1, 10, 5),
           ("FINE10", 10, .5, 5, 3), ("NO_OVERLAP10", 10, 1, 10, 5), ("UNIQUE10", 10, 1, 10, 5)]
tables, counts, balance, blocks = [], [], [], []


def mean(v, weights=None):
    return np.average(v, weights=weights) if len(v) else np.nan


def diagnostics(tab, design, tf, m, w, p, k):
    pool = tab[tab.block.notna()]
    cases = pool[pool.role == "focus"]
    refs = pool[pool.role == "reference"]
    c = cases[cases.status == "MATCHED"]
    b = refs[refs.status == "MATCHED"]
    wt = b.weight.to_numpy()
    require(np.isclose(wt.sum(), len(c)), "每个 TF 的权重")
    ess = wt.sum()**2 / (wt @ wt) if len(wt) else np.nan
    counts.append([design, tf, m, w, p, k, (tab.role == "focus").sum(), (tab.role == "reference").sum(),
                   len(cases), len(refs), len(c), len(b), c.block.nunique(), ess, b.weight.max()])
    # 用匹配前两组总体方差的均值开方作分母。匹配前后均使用相同尺度。
    for col in ("log2_mean", "target_pct", "eligible_groups"):
        left, right = mean(cases[col]), mean(refs[col])
        sd = np.sqrt((cases[col].var(ddof=0) + refs[col].var(ddof=0))/2)
        after, weighted = mean(c[col]), mean(b[col], wt)
        balance.append([design, tf, col, sd, left, right, (left-right)/sd if sd > 0 else np.nan,
                        after, weighted, (after-weighted)/sd if sd > 0 else np.nan])

for design, m, w, p, k in designs:
    d = x[ids].copy()
    d.insert(0, "design", design)
    d["role"] = np.where(focus, "focus", "reference")
    d["mean_target"] = x.mean_target
    d["log2_mean"] = np.log2(x.mean_target)
    d["target_pct"] = x.target_pct
    d["eligible_groups"] = a[f"eligible_{m}"]
    # 先列排除原因。无合适同层参考的关系留在表内，不跨 TF 借用背景。
    drop = (~focus & x.binding.ne("NO_OVERLAP")) if design == "NO_OVERLAP10" else False
    dup = shared if design == "UNIQUE10" else False
    d["status"] = np.select([~same_tf, d.eligible_groups.eq(0), drop, dup],
                            ["OTHER_TF", "UNAVAILABLE", "EXCLUDED_BINDING", "SHARED_TARGET"],
                            default="POOL")
    pool = d.status.eq("POOL")
    expr = np.floor(d.log2_mean/w).astype(int)
    detect = np.minimum(np.floor(x.target_pct/p), 100/p-1).astype(int)
    groups = (d.eligible_groups-1)//k
    label = d.TF+":"+expr.astype(str)+":"+detect.astype(str)+":"+groups.astype(str)
    d["block"] = label.where(pool)
    freq = focus[pool].groupby(d.loc[pool, "block"]).agg(["sum", "size"])
    d["n_focus"] = d.block.map(freq["sum"])
    d["n_reference"] = d.block.map(freq["size"]-freq["sum"])
    d.loc[pool & d.n_focus.eq(0), "status"] = "NO_FOCUS"
    d.loc[pool & d.n_reference.eq(0), "status"] = "NO_REFERENCE"
    matched = d.status.eq("POOL")
    d.loc[matched, "status"] = "MATCHED"
    # 层内重点各占 1，参考各占 重点数/参考数。每条关系每个设计只进入一层。
    d["weight"] = np.nan
    d.loc[matched & focus, "weight"] = 1.
    controls = matched & ~focus
    d.loc[controls, "weight"] = d.loc[controls, "n_focus"]/d.loc[controls, "n_reference"]
    blocks.append(d.loc[controls, ["design", "block", "TF", "n_focus", "n_reference", "weight"]]
                  .drop_duplicates().sort_values("block").rename(columns={"weight": "reference_weight"}))
    for tf in ["ALL"]+tfs:
        diagnostics(d[same_tf] if tf == "ALL" else d[d.TF == tf], design, tf, m, w, p, k)
    tables.append(d)

out.mkdir(parents=True)


def save(tab, name):
    tab.to_csv(out/name, sep="\t", index=False, mode="x", na_rep="NA", float_format="%.12g")


all_rows = pd.concat(tables, ignore_index=True)
save(all_rows, "matches.tsv.gz")
save(all_rows[all_rows.role == "focus"], "robust.tsv")
save(pd.concat(blocks), "blocks.tsv")
sizes = pd.DataFrame(counts, columns=["design", "TF", "min_mc", "log2_width", "pct_width", "group_width",
                    "focus_total", "ref_total", "focus_pool", "ref_pool", "focus_matched", "ref_matched",
                    "blocks", "ref_ess", "max_ref_weight"])
save(sizes, "by_tf.tsv")
save(pd.DataFrame(balance, columns=["design", "TF", "feature", "scale", "before_focus", "before_ref",
                                   "before_smd", "after_focus", "after_ref", "after_smd"]), "balance.tsv")
print("DONE 63B", len(all_rows), "records", len(designs), "designs", out)
print(sizes.loc[sizes.TF == "ALL", ["design", "focus_matched", "ref_matched", "blocks"]].to_string(index=False))
