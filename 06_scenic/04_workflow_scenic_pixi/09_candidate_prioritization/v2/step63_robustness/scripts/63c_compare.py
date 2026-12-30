"""63C。对比同层表达支持率，按关系和 TF 分别等权，记录逐个去掉 TF 的变化。
项目根目录执行 63c_compare.py rice。先看 comparison/rice/contrasts.tsv、robust.tsv。
"""
import sys
import re
from pathlib import Path

import numpy as np
import pandas as pd

if len(sys.argv) != 2 or not re.fullmatch("[A-Za-z0-9][A-Za-z0-9_-]*", sys.argv[1]):
    sys.exit("用法  63c_compare.py rice")
root = Path("09_candidate_prioritization/v2/step63_robustness")
a = root/"sensitivity"/sys.argv[1]
b = root/"matching"/sys.argv[1]
out = root/"comparison"/sys.argv[1]
if out.exists() or out.is_symlink() or out.parent.is_symlink():
    sys.exit(f"{out} 已存在或指向链接，请复检原结果或更换运行名。")


def require(ok, label):
    if not ok:
        sys.exit("请核对 " + label)


ids = ["review_order", "priority", "TF", "target"]
edges = pd.read_table(a/"all_edges.tsv")
core = edges.binding.eq("P1_ALL_96")
focus = edges[core].copy()
genes = sorted(focus.TF.unique())
require(len(edges) == 19424 and not edges.duplicated(["TF", "target"]).any()
        and len(focus) == 187 and len(genes) == 7, "候选全集")
matches = {}
for d in pd.read_table(b/"matches.tsv.gz", chunksize=len(edges)):
    d = d.reset_index(drop=True)
    name = d.design.iloc[0]
    require(d[ids].equals(edges[ids]) and d.design.eq(name).all() and name not in matches
            and d.role.eq("focus").equals(core), "匹配主键、分组和行序")
    ix = d.status.eq("MATCHED")
    weight = d.loc[ix & ~core, "n_focus"]/d.loc[ix & ~core, "n_reference"]
    require(d.weight.notna().equals(ix) and d.loc[ix & core, "weight"].eq(1).all()
            and np.allclose(weight, d.loc[weight.index, "weight"], atol=1e-10, rtol=0), "匹配权重")
    matches[name] = d
variants = ["MAIN10", "FINE10", "NO_OVERLAP10", "UNIQUE10"]
require(set(matches) == set(variants+["MAIN15", "MAIN20"]), "六种设计")
primary = matches["MAIN10"]
focus["match_status"] = primary.status
focus["block"] = primary.block
focus["n_reference"] = primary.n_reference
for design in variants[1:]:
    focus[design] = matches[design].status

# 两项指标分别回答“是否至少有一组命中”和“各自可比组中有多大比例命中”。
metrics = ["focus_pct", "ref_pct", "diff_pp", "focus_group_pct", "ref_group_pct", "group_diff_pp"]
by_gene, totals, omitted = [], [], []


def aggregate(z, method):
    z = z[z.n_focus > 0]
    weight = z.n_focus.to_numpy() if method == "edge" else None
    values = np.average(z[metrics], axis=0, weights=weight) if len(z) else [np.nan]*6
    return [method, len(z), z.n_focus.sum(), z.n_ref.sum(), *values]


def compare(name, tab, outcome):
    d = matches[name]
    use = d.status.eq("MATCHED")
    require((tab.eligible_groups == d.eligible_groups).all() and tab.hit[use].notna().all(), "可比组分母")
    rows = []
    for tf in genes:
        take = use & d.TF.eq(tf)
        left, right = take & core, take & ~core
        count, nref = int(left.sum()), int(right.sum())
        w = d.weight[right].to_numpy()
        require(abs(w.sum()-count) < 1e-8 and bool(count) == bool(nref), "TF 内权重")
        values = []
        for x in (tab.hit, tab.hit_groups/tab.eligible_groups):
            if count:
                u, v = 100*x[left].mean(), 100*np.average(x[right], weights=w)
                values.extend([u, v, u-v])
            else:
                values.extend([np.nan]*3)
        rows.append([name, outcome, tf, count, nref, *values])
    by_gene.extend(rows)
    z = pd.DataFrame(rows, columns=["design", "setting", "TF", "n_focus", "n_ref"]+metrics)
    for method in ("edge", "TF"):
        totals.append([name, outcome]+aggregate(z, method))
        if name == "MAIN10" and outcome in ("BASE", "M10_R30_D10"):
            for tf in genes:
                omitted.append([name, outcome, tf]+aggregate(z[z.TF != tf], method))

# 主设置族逐个对应样本量门槛。三个附加匹配设计仅对照第 62 步的两个原判据。
seen = set()
for part in pd.read_table(a/"support.tsv.gz", chunksize=len(edges)):
    tab = part.reset_index(drop=True)
    key = tab.setting.iloc[0]
    require(tab[ids].equals(edges[ids]) and tab.setting.eq(key).all() and key not in seen
            and tab.hit.notna().equals(tab.eligible_groups.gt(0))
            and tab.hit.fillna(0).eq(tab.hit_groups.gt(0)).all(), "设置记录")
    seen.add(key)
    if key in ("BASE", "M10_R30_D10"):
        for design in variants:
            compare(design, tab, key)
        bg = primary.status.eq("MATCHED") & ~core
        rate = tab.hit[bg].groupby(primary.block[bg]).mean()*100
        field = "ref_base_pct" if key == "BASE" else "ref_strict_pct"
        focus[field] = focus.block.map(rate)
    else:
        compare("MAIN"+key[1:3], tab, key)
require(len(seen) == 28 and len(totals) == 68, "设置或汇总行数")

# 类型清单与强反向提示只供回查，不改变第 61 步排序。
ctx = pd.read_table(a/"robust_contexts.tsv")
require(len(ctx) == 10472 and not ctx.duplicated(["TF", "target", "organ", "cell_type"]).any()
        and ctx.groupby("review_order").size().eq(56).all()
        and set(ctx.review_order) == set(focus.review_order), "重点分组")
labels = ctx.organ+"="+ctx.cell_type
for flag, col, denom in [(ctx.strict.eq(1), "strict_types", "eligible_10"),
                         (ctx.settings_hit.eq(27), "all_27_types", "eligible_20"),
                         (ctx.strong_opposite.eq(1), "strong_opposite_types", "eligible_10")]:
    values = labels[flag].groupby(ctx.review_order[flag]).agg("|".join)
    focus[col] = focus.review_order.map(values).fillna("NONE").where(focus[denom].gt(0))

out.mkdir(parents=True)


def save(d, name):
    d.to_csv(out/name, sep="\t", index=False, mode="x", na_rep="NA", float_format="%.12g")


summary_cols = ["weighting", "n_tf", "n_focus", "n_ref"]+metrics
save(pd.DataFrame(by_gene, columns=["design", "setting", "TF", "n_focus", "n_ref"]+metrics), "by_tf.tsv")
save(pd.DataFrame(totals, columns=["design", "setting"]+summary_cols), "contrasts.tsv")
save(pd.DataFrame(omitted, columns=["design", "setting", "omit_TF"]+summary_cols), "leave_one_tf.tsv")
save(focus, "robust.tsv")
print("DONE 63C", len(totals), "comparisons", len(omitted), "leave-one-TF", len(focus), "focus", out)
