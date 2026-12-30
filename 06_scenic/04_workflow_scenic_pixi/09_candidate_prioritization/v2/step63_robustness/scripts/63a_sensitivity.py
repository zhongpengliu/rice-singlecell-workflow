"""63A。从第 62 步每份样本的统计量重算 27 组门槛，保留原基础条件。
从项目根目录运行 63a_sensitivity.py rice。完成后看 sensitivity/rice/by_setting.tsv。
"""
import gzip
import sys
import re
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd

if len(sys.argv) != 2 or not re.fullmatch("[A-Za-z0-9][A-Za-z0-9_-]*", sys.argv[1]):
    sys.exit("用法  63a_sensitivity.py rice")
root = Path("09_candidate_prioritization/v2")
src = root/"step62_expression_support"
out = root/"step63_robustness"/"sensitivity"/sys.argv[1]
if out.exists() or out.is_symlink() or out.parent.is_symlink():
    sys.exit(f"{out} 已存在或指向链接，请复检原结果或更换运行名。")


def require(ok, message):
    if not ok:
        sys.exit("请核对 " + message)


# 每个块包含一个器官内细胞类型的全部候选。按主键和第 61 步行序核对。
ids = ["review_order", "priority", "TF", "target"]
x = pd.read_table(src/"review"/sys.argv[1]/"all_edges.tsv")
keys = x[ids+["binding"]].copy()
focus = x.binding.eq("P1_ALL_96").to_numpy()
n = len(x)
require(n == 19424 and not x.duplicated(["TF", "target"]).any() and (x.TF != x.target).all()
        and np.array_equal(x.review_order, np.arange(1, n+1)) and focus.sum() == 187
        and np.array_equal(focus, x.priority.isin(["01A", "01B"])), "候选主键和档位")
known = pd.read_table("08_sample_audit/coverage/rice/replicates.tsv")
sizes = {(g.organ, g.cell_type): (g.n_metacells_Rep1, g.n_metacells_Rep2)
         for g in known.itertuples()}
require(len(sizes) == len(known) == 56, "第 57 步分组")

# BASE 与第 62 步 localized 对应。M10_R30_D10 对应原 sensitivity。
grid = list(product([10, 15, 20], [20, 30, 40], [5, 10, 15]))
settings = [(10, 0, 0)] + grid
names = ["BASE"] + [f"M{m}_R{r}_D{p}" for m, r, p in grid]
standard = names.index("M10_R30_D10")
eps = 1e-10
eligible = {m: np.zeros(n, int) for m in (10, 15, 20)}
hits = np.zeros((len(settings), n), int)
opposite = np.zeros(n, int)
strong = np.zeros(n, int)
groups = []
seen = set()


def flag(ok, yes):
    return np.where(ok, yes.astype(int), np.nan)


# 仅按块读取所需列。保留未知类型供追溯，但不判定其特异性。
fields = ["n_mc", "other_mc", "status", "pearson", "spearman", "joint_n",
          "delta_tf", "delta_target", "delta_joint_pp", "equal_joint_pp"]
cols = ids + ["organ", "cell_type"] + [p+"_"+k for p in ("Rep1", "Rep2") for k in fields]
reader = pd.read_table(src/"cell_type"/sys.argv[1]/"all.tsv.gz", usecols=cols, chunksize=n)
for part in reader:
    d = part.reset_index(drop=True)
    require(d[ids].equals(x[ids]), "第 62 步分组表主键和行序")
    organ, cell = d.loc[0, ["organ", "cell_type"]]
    key = (organ, cell)
    require(key in sizes and key not in seen and d.organ.eq(organ).all() and d.cell_type.eq(cell).all()
            and d.Rep1_n_mc.eq(sizes[key][0]).all() and d.Rep2_n_mc.eq(sizes[key][1]).all(), "组别或样本数")
    seen.add(key)
    size = min(sizes[key])
    rest = np.minimum(d.Rep1_other_mc, d.Rep2_other_mc).to_numpy()
    ok = (d.Rep1_status.eq("OK") & d.Rep2_status.eq("OK")).to_numpy()
    ok &= (rest >= 10) & (cell not in ("SP-unknown", "Seed-unknown"))
    corr = d[[p+"_"+k for p in ("Rep1", "Rep2") for k in ("pearson", "spearman")]].to_numpy()
    joint = np.minimum(d.Rep1_joint_n, d.Rep2_joint_n).to_numpy()
    delta = d[[p+"_"+k for p in ("Rep1", "Rep2") for k in ("delta_joint_pp", "equal_joint_pp")]].to_numpy()
    means = d[[p+"_"+k for p in ("Rep1", "Rep2") for k in ("delta_tf", "delta_target")]].to_numpy()
    require(all(np.isfinite(v[ok]).all() for v in (corr, delta, means)), "可比组的表达统计")
    rmin, dmin = corr.min(1), delta.min(1)
    base = ok & (joint >= 3) & (means.min(1) > eps) & (rmin > eps) & (dmin > eps)
    for m in eligible:
        eligible[m] += ok & (size >= m) & (rest >= m)
    hits[0] += base
    passes = np.zeros(n, int)
    for j, (m, r, p) in enumerate(grid, 1):
        passed = base & (size >= m) & (rest >= m) & (rmin >= r/100) & (dmin >= p)
        hits[j] += passed
        passes += passed
        if j == standard:
            strict = passed

    # 样本间反向要求每份样本内部两种系数同号。强反向不要求表达差为正。
    pos = (corr > eps).reshape(n, 2, 2).all(2)
    neg = (corr < -eps).reshape(n, 2, 2).all(2)
    opp = ok & ((pos[:, 0] & neg[:, 1]) | (neg[:, 0] & pos[:, 1]))
    conflict = opp & (np.abs(corr).min(1) >= .30) & (joint >= 3)
    opposite += opp
    strong += conflict
    tested = sum((ok & (size >= m) & (rest >= m)).astype(int)*9 for m in eligible)
    detail = d[ids+["organ", "cell_type"]].copy()
    detail["min_mc"] = size
    detail["min_other_mc"] = rest
    detail["min_joint"] = joint
    detail["min_corr"] = np.where(ok, rmin, np.nan)
    detail["min_pp"] = np.where(ok, dmin, np.nan)
    detail["base"] = flag(ok, base)
    detail["strict"] = flag(ok, strict)
    detail["opposite"] = flag(ok, opp)
    detail["strong_opposite"] = flag(ok, conflict)
    detail["settings_tested"] = tested
    detail["settings_hit"] = np.where(ok, passes, np.nan)
    groups.append(detail.loc[focus])

require(seen == set(sizes) and np.array_equal(eligible[10], x.cell_type_comparable)
        and np.array_equal(hits[0], x.cell_type_localized)
        and np.array_equal(hits[standard], x.cell_type_sensitivity), "第 62 步可比组数和两个原判据")

# 每条关系在每种设置下只计一次。可比组数为零时 hit 缺失。
tested = sum((v > 0).astype(int)*9 for v in eligible.values())
passed = (hits[1:] > 0).sum(0)
require(np.array_equal(passed == 27, hits[-1] > 0) and np.all(passed <= tested), "设置嵌套")
result = keys.copy()
for m, v in eligible.items():
    result[f"eligible_{m}"] = v
result["base_groups"] = hits[0]
result["strict_groups"] = hits[standard]
result["opposite_groups"] = opposite
result["strong_opposite_groups"] = strong
result["settings_tested"] = tested
result["settings_hit"] = np.where(tested > 0, passed, np.nan)
result["hit_fraction"] = np.divide(passed, tested, out=np.full(n, np.nan), where=tested > 0)
result["all_27"] = flag(tested == 27, passed == 27)

out.mkdir(parents=True)


def save(tab, name):
    tab.to_csv(out/name, sep="\t", index=False, mode="x", na_rep="NA", float_format="%.12g")


save(result, "all_edges.tsv")
save(result[focus], "robust.tsv")
save(pd.concat(groups), "robust_contexts.tsv")
parts = {"all": np.ones(n, bool), "robust": focus, "remaining": ~focus,
         "01A": x.priority.eq("01A").to_numpy(), "01B": x.priority.eq("01B").to_numpy()}
summary = []
with gzip.open(out/"support.tsv.gz", "xt", encoding="utf-8", compresslevel=3) as f:
    for j, (m, r, p) in enumerate(settings):
        is_ok = eligible[m] > 0
        found = hits[j] > 0
        tab = x[ids].assign(setting=names[j], eligible_groups=eligible[m], hit_groups=hits[j],
                            hit=flag(is_ok, found))
        tab.to_csv(f, sep="\t", index=False, header=j == 0, na_rep="NA", float_format="%.12g")
        for label, mask in parts.items():
            summary.append([names[j], m, r/100, p, label, mask.sum(), is_ok[mask].sum(),
                            found[mask].sum(), eligible[m][mask].sum(), hits[j][mask].sum()])
save(pd.DataFrame(summary, columns=["setting", "min_mc", "min_corr", "min_pp", "cohort", "edges",
                                    "evaluable", "supported", "eligible_groups", "hit_groups"]), "by_setting.tsv")
print("DONE 63A", n, "edges", focus.sum(), "focus", len(grid), "settings + BASE",
      "all_27", (passed[focus] == 27).sum(), out)
