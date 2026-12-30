"""62B。汇总三个已复检范围，保留第 61 步顺序。参数为 62A 与本步共用的运行名。
先看 review/运行名/summary.tsv 和 robust_edges.tsv，再按 TF、target 查 robust_contexts.tsv。
"""
import gzip
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

if len(sys.argv) != 2 or not re.fullmatch("[A-Za-z0-9][A-Za-z0-9_-]*", sys.argv[1]):
    sys.exit("用法  62b_review.py rice")
run = sys.argv[1]
module = Path("09_candidate_prioritization/v2")
base = module/"step62_expression_support"
out = base/"review"/run
if out.parent.is_symlink() or out.is_symlink() or out.exists():
    sys.exit(f"{out} 已存在或指向链接，请直接复检或换新名称。")


def require(ok, label):
    if not ok:
        sys.exit("请核对 " + label)


def write(frame, filename):
    frame.to_csv(out/filename, sep="\t", index=False, mode="x", na_rep="NA", float_format="%.12g")


# 第 61 步作为关系索引。RSS 是整个 Regulon 的背景，只作标记。
ids = ["review_order", "priority", "TF", "target"]
source = module/"step61_ranking/ranking"/run
edges = pd.read_table(source/"ranked_edges.tsv", usecols=ids+["regulon", "binding", "status"])
edges = edges.sort_values("review_order").reset_index(drop=True)
core = edges.binding.eq("P1_ALL_96")
require(len(edges) == 19424 and core.sum() == 187 and not edges.duplicated(["TF", "target"]).any(),
        "第 61 步候选")
rss = pd.read_table(source/"contexts.tsv", dtype=str, keep_default_na=False)
require(len(rss) == 390 and not rss.duplicated(["TF", "grouping", "group"]).any(), "RSS 分组")
states = {"TRUE": "KEPT", "FALSE": "DROPPED", "NA": "UNAVAILABLE"}
lookup = {(r.grouping, r.group, r.TF): states[r.kept10] for r in rss.itertuples()}


def rss_for(kind, group):
    values = {t: lookup.get((kind, group, t), "NOT_LISTED") for t in edges.TF.unique()}
    return edges.TF.map(values)


def checked(block, name):
    block = block.reset_index(drop=True)
    require(block[ids].equals(edges[ids]), "主键和行序 " + name)
    return block


whole = checked(pd.read_table(base/"global"/run/"all.tsv.gz"), "global")
summary = edges.rename(columns={"status": "model_status"}).join(whole.drop(columns=ids))
summary["r_minus_within_organ"] = summary.pearson - summary.within_organ_r
group_rows, focus, names = [], [], [[] for _ in range(len(edges))]
eps = 1e-10


def flags(ok, test):
    # 1、0 仅用于可评估行；其余保留 NA。
    return np.where(ok, test.astype(int), np.nan)


def classify(d, level, organ, cell):
    a = d[[f"{p}_{k}" for p in ("Rep1", "Rep2") for k in ("pearson", "spearman")]].to_numpy()
    ok = (d.Rep1_status.eq("OK") & d.Rep2_status.eq("OK")).to_numpy()
    require(np.isfinite(a[ok]).all(), "两份样本的相关系数")
    high, low = a > eps, a < -eps
    opposite = ((high[:, :2].all(1) & low[:, 2:].all(1)) | (low[:, :2].all(1) & high[:, 2:].all(1)))
    state = np.select([~ok, high.all(1), low.all(1), opposite],
                      ["UNAVAILABLE", "BOTH_POS", "BOTH_NEG", "OPPOSITE"], default="MIXED")
    z = d[ids+["organ", "cell_type"]].copy()
    z["rss_organ"] = rss_for("organ", organ)
    unknown = cell in ("SP-unknown", "Seed-unknown")
    z["rss_type"] = rss_for("cell_type", "Unknown" if unknown else cell) if level == "cell_type" else "NA"
    z["paired"] = state
    z["min_corr"] = np.where(ok, a.min(axis=1), np.nan)
    z["min_joint"] = np.minimum(d.Rep1_joint_n, d.Rep2_joint_n)
    co = (state == "BOTH_POS") & z.min_joint.ge(3)
    z["co_positive"] = flags(ok, co)
    for name in ("min_delta_pp", "min_equal_pp", "higher", "localized", "sensitivity"):
        z[name] = np.nan
    if level == "cell_type":
        z["min_delta_pp"] = np.minimum(d.Rep1_delta_joint_pp, d.Rep2_delta_joint_pp)
        z["min_equal_pp"] = np.minimum(d.Rep1_equal_joint_pp, d.Rep2_equal_joint_pp)
        possible = ok & d.Rep1_other_mc.ge(10) & d.Rep2_other_mc.ge(10) & (not unknown)
        # 两份样本分别和各自同器官的其他细胞类型比较。等权复查共同检出率差。
        higher = (d.Rep1_delta_tf.gt(eps) & d.Rep1_delta_target.gt(eps)
                  & d.Rep2_delta_tf.gt(eps) & d.Rep2_delta_target.gt(eps) & z.min_delta_pp.gt(eps))
        local = co & higher & z.min_equal_pp.gt(eps)
        z["higher"] = flags(possible, higher)
        z["localized"] = flags(possible, local)
        z["sensitivity"] = flags(possible, local & z.min_corr.ge(.30)
                                 & z.min_delta_pp.ge(10) & z.min_equal_pp.ge(10))
        for i in np.flatnonzero(z.localized.eq(1)):
            names[i].append(organ+"="+cell)
    return z


# 每组先判定两份样本能否比较，再计方向。全量与重点结果均保留，不覆盖原分级。
def results(z):
    return dict(evaluable=z.paired.ne("UNAVAILABLE"), positive=z.paired.eq("BOTH_POS"),
                negative=z.paired.eq("BOTH_NEG"), opposite=z.paired.eq("OPPOSITE"),
                mixed=z.paired.eq("MIXED"), co_positive=z.co_positive.eq(1),
                comparable=z.localized.notna(), higher=z.higher.eq(1),
                localized=z.localized.eq(1), sensitivity=z.sensitivity.eq(1))


out.mkdir(parents=True)
with gzip.open(out/"contexts.tsv.gz", "xt", encoding="utf-8", compresslevel=3) as f:
    for level, groups in [("organ", 8), ("cell_type", 56)]:
        seen, total = set(), {}
        reader = pd.read_table(base/level/run/"all.tsv.gz", chunksize=len(edges))
        for part in reader:
            d = checked(part, level)
            org, cell = d.loc[0, ["organ", "cell_type"]]
            require(d.organ.eq(org).all() and d.cell_type.eq(cell).all() and (org, cell) not in seen,
                    "分组 " + level)
            seen.add((org, cell))
            z = classify(d, level, org, cell)
            z.to_csv(f, sep="\t", index=False, header=not focus, na_rep="NA", float_format="%.12g")
            focus.append(z.loc[core])
            tests = results(z)
            for k, v in tests.items():
                if level == "cell_type" or k not in ("comparable", "higher", "localized", "sensitivity"):
                    total[k] = total.get(k, 0) + v.to_numpy(dtype=int)
            for label, mask in [("robust", core), ("remaining", ~core)]:
                row = dict(organ=org, cell_type=cell, cohort=label, edges=int(mask.sum()))
                row.update({k: int(v[mask].sum()) if k in total else np.nan for k, v in tests.items()})
                group_rows.append(row)
        require(len(seen) == groups, "组数 " + level)
        for name, values in total.items():
            summary[level+"_"+name] = values

summary["localized_types"] = ["|".join(row) or ("NONE" if n else "NA")
                              for row, n in zip(names, summary.cell_type_comparable)]
write(pd.concat(focus, ignore_index=True), "robust_contexts.tsv")
write(pd.DataFrame(group_rows), "by_group.tsv")
write(summary, "all_edges.tsv")
write(summary.loc[core], "robust_edges.tsv")


def counts(z):
    # 以下统计按不同 TF–target 关系去重。只要在一个组达到条件就计一次。
    def any_group(field):
        return int(z[field].gt(0).sum())
    return dict(edges=len(z), TFs=z.TF.nunique(), targets=z.target.nunique(),
                overall_positive=int((z.status.eq("OK") & z.pearson.gt(eps) & z.spearman.gt(eps)).sum()),
                within_organ_negative=int((z.pearson.gt(eps) & z.within_organ_r.lt(-eps)).sum()),
                within_stratum_negative=int((z.pearson.gt(eps) & z.within_sample_type_r.lt(-eps)).sum()),
                organ_evaluable=any_group("organ_evaluable"), organ_co_positive=any_group("organ_co_positive"),
                organ_opposite=any_group("organ_opposite"), type_evaluable=any_group("cell_type_evaluable"),
                type_co_positive=any_group("cell_type_co_positive"), type_opposite=any_group("cell_type_opposite"),
                type_comparable=any_group("cell_type_comparable"), type_higher=any_group("cell_type_higher"),
                localized=any_group("cell_type_localized"), sensitivity=any_group("cell_type_sensitivity"))


parts = {"all": summary, "robust": summary.loc[core], "remaining": summary.loc[~core],
         "01A": summary[summary.priority == "01A"], "01B": summary[summary.priority == "01B"]}
write(pd.DataFrame([dict(cohort=k, **counts(v)) for k, v in parts.items()]), "summary.tsv")
by_tf = [dict(cohort=k, TF=t, **counts(sub)) for k in ("robust", "remaining")
         for t, sub in parts[k].groupby("TF")]
write(pd.DataFrame(by_tf).drop(columns="TFs"), "by_tf.tsv")
print("DONE 62B", len(edges), "edges", int(core.sum()), "focus", "localized", counts(parts["robust"])["localized"])
print(out/"summary.tsv", out/"robust_edges.tsv")
