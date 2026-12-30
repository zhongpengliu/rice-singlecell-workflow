"""63D。固定同 TF 匹配层和每层的重点数，只置换关系标签，不打乱样本与细胞。
用法  63d_permute.py rice。查看 permutation/rice/tests.tsv。只检验两个原判据。
"""
import sys
import re
from pathlib import Path

import numpy as np
import pandas as pd

if len(sys.argv) != 2 or not re.fullmatch("[A-Za-z0-9][A-Za-z0-9_-]*", sys.argv[1]):
    sys.exit("用法  63d_permute.py rice")
root = Path("09_candidate_prioritization/v2/step63_robustness")
run = sys.argv[1]
out = root/"permutation"/run
if out.exists() or out.is_symlink() or out.parent.is_symlink():
    sys.exit(f"{out} 已存在或指向链接，请复检原结果或更换运行名。")


def require(ok, label):
    if not ok:
        sys.exit("请核对 " + label)


draws = 19999
seeds = {"MAIN10": 63001, "FINE10": 63002, "NO_OVERLAP10": 63003, "UNIQUE10": 63004}
outcomes = ["BASE", "M10_R30_D10"]
ids = ["review_order", "priority", "TF", "target"]
a = pd.read_table(root/"sensitivity"/run/"all_edges.tsv")
c = pd.read_table(root/"comparison"/run/"contrasts.tsv").set_index(["design", "setting", "weighting"],
                                                                    verify_integrity=True)
require(len(a) == 19424 and a.binding.eq("P1_ALL_96").sum() == 187
        and not a.duplicated(["TF", "target"]).any() and len(c) == 68, "关系和比较表")
y = (a[["base_groups", "strict_groups"]].to_numpy() > 0).astype(int)
records = []


def permute(z, design):
    rng = np.random.Generator(np.random.PCG64(seeds[design]))
    n_tf = z[z.role == "focus"].groupby("TF").size()
    n_case = n_tf.sum()
    # 维度依次为置换次数、权重口径、原判据。两个判据共用同一批随机标签。
    null = np.zeros((draws, 2, 2))
    observed = np.zeros((2, 2))
    for block, t in z.groupby("block", sort=True):
        t = t.sort_values("review_order")
        case = t.role.eq("focus").to_numpy()
        m, r = int(case.sum()), int((~case).sum())
        require(m > 0 and r > 0 and t.TF.nunique() == 1 and t.n_focus.eq(m).all()
                and t.n_reference.eq(r).all(), "匹配层 " + block)
        # 每层用最小的 m 个随机数选出 m 个位置，相当于不放回抽取重点标签。
        values = y[t.index]
        idx = rng.random((draws, m+r)).argsort(axis=1, kind="stable")[:, :m]
        picks = values[idx].sum(axis=1)
        delta = picks/m - (values.sum(0)-picks)/r
        real = values[case].mean(0) - values[~case].mean(0)
        tf = t.TF.iloc[0]
        for i, w in enumerate([m/n_case, m/(len(n_tf)*n_tf[tf])]):
            observed[i] += 100*w*real
            null[:, i] += 100*w*delta

    for j, outcome in enumerate(outcomes):
        for i, method in enumerate(["edge", "TF"]):
            row = c.loc[(design, outcome, method)]
            effect = observed[i, j]
            require(abs(row.diff_pp-effect) < 2e-8 and row.n_focus == n_case
                    and row.n_ref == len(z)-n_case and row.n_tf == len(n_tf), "第 63C 步效应或分母")
            sims = null[:, i, j]
            lower, upper = np.quantile(sims, [.025, .975])
            tail = int((np.abs(sims) >= abs(effect)-1e-10).sum())
            p = (tail+1)/(draws+1) if np.ptp(sims) > 1e-10 else np.nan
            records.append([design, outcome, method, len(n_tf), n_case, len(z)-n_case, z.block.nunique(),
                            seeds[design], draws, effect, sims.mean(), sims.std(ddof=1), lower, upper, tail, p])


for d in pd.read_table(root/"matching"/run/"matches.tsv.gz", chunksize=len(a)):
    d = d.reset_index(drop=True)
    name = d.design.iloc[0]
    require(d[ids].equals(a[ids]) and d.design.eq(name).all()
            and d.role.eq("focus").equals(a.binding.eq("P1_ALL_96")), "匹配顺序与角色")
    if name in seeds:
        used = d.status.eq("MATCHED")
        require(d.block[used].notna().all() and a.eligible_10[used].gt(0).all(), "置换的可比性")
        permute(d[used], name)

# 预先固定 4 个匹配设计 × 2 个判据 × 2 种权重，统一进行 Holm 校正。
tests = pd.DataFrame(records, columns=["design", "setting", "weighting", "n_tf", "n_focus", "n_ref",
                     "blocks", "seed", "permutations", "diff_pp", "null_mean_pp", "null_sd_pp",
                     "null_lo_pp", "null_hi_pp", "extreme", "p_two_sided"])
require(len(tests) == 16 and not tests.duplicated(["design", "setting", "weighting"]).any(), "16 个对照")
pvals = tests.p_two_sided.dropna().sort_values()
adjusted = np.maximum.accumulate(pvals.to_numpy()*(len(tests)-np.arange(len(pvals))))
tests["p_holm"] = pd.Series(np.minimum(adjusted, 1.), index=pvals.index)
out.mkdir(parents=True)
tests.to_csv(out/"tests.tsv", sep="\t", index=False, mode="x", na_rep="NA", float_format="%.12g")
print("DONE 63D", len(tests), "tests", draws, "permutations per design", out)
