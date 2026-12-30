"""63D 只读复检。从 62B 与匹配名单重建观测量，按随机数分位点重放抽样。
用法 check_permutation.py rice。检查 PASS 63D 和模拟标准差与超几何理论值的偏差。
"""
import csv
import gzip
import math
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

if len(sys.argv) != 2 or not re.fullmatch("[A-Za-z0-9][A-Za-z0-9_-]*", sys.argv[1]):
    sys.exit("用法  check_permutation.py rice")
run = sys.argv[1]
root = Path("09_candidate_prioritization/v2")
here = root/"step63_robustness"
result = here/"permutation"/run/"tests.tsv"
if not result.is_file() or any(p.is_symlink() for p in (result, result.parent, result.parent.parent)):
    sys.exit("请检查置换表和目录")


def check(ok, item):
    if not ok:
        sys.exit("复检不符 " + str(item))


def table(path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


variants = ["MAIN10", "FINE10", "NO_OVERLAP10", "UNIQUE10"]
index = table(root/"step62_expression_support/review"/run/"all_edges.tsv")
check(len(index) == 19424 and sum(x["binding"] == "P1_ALL_96" for x in index) == 187, "62B")
layers = {v: defaultdict(list) for v in variants}
seen = Counter()
with gzip.open(here/"matching"/run/"matches.tsv.gz", "rt", encoding="utf-8") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        name = r["design"]
        sid = seen[name]
        seen[name] += 1
        check(sid < len(index), name)
        x = index[sid]
        check(all(x[k] == r[k] for k in ("review_order", "priority", "TF", "target", "binding")), sid)
        if name in layers and r["status"] == "MATCHED":
            check(int(x["cell_type_comparable"]) > 0, "可比类型")
            layers[name][r["block"]].append(x)
check(len(seen) == 6 and all(n == 19424 for n in seen.values()) and all(layers.values()), "匹配行数")

# 固定 PCG64 的随机数序列。按第 m 小的值定标签，不调用处理脚本的排序或效应函数。
B = 19999
expected, sd_errors = [], []
for k, name in enumerate(variants):
    seed = 63001+k
    rng = np.random.Generator(np.random.PCG64(seed))
    strata = layers[name]
    cases = Counter(x["TF"] for block in strata.values() for x in block if x["binding"] == "P1_ALL_96")
    total = sum(cases.values())
    nref = sum(map(len, strata.values()))-total
    effects = np.zeros((2, 2, B+1))
    variance = np.zeros((2, 2))
    for key in sorted(strata):
        block = strata[key]
        gene = block[0]["TF"]
        n = len(block)
        true_case = np.array([x["binding"] == "P1_ALL_96" for x in block])
        m = int(true_case.sum())
        check(0 < m < n and all(x["TF"] == gene for x in block), key)
        u = rng.random(n*B).reshape(B, n)
        cutoff = np.partition(u, m-1, axis=1)[:, m-1, None]
        picked = u <= cutoff
        extra = np.flatnonzero(picked.sum(1) != m)
        for row in extra:
            candidates = sorted(range(n), key=lambda i: u[row, i])
            picked[row, candidates[m:]] = False
        check(np.all(picked.sum(1) == m), key)
        for j, col in enumerate(["cell_type_localized", "cell_type_sensitivity"]):
            hit = np.array([int(x[col]) > 0 for x in block])
            count = int(hit.sum())
            z = np.append(picked[:, hit].sum(1), (true_case & hit).sum())
            # 每层命中数服从固定边际的超几何分布。最后一列是观测值。
            v = m*(n-m)/(n-1)*(count/n)*(1-count/n)
            for h, denom in enumerate([total, len(cases)*cases[gene]]):
                effects[j, h] += 100*(n*z-count*m)/((n-m)*denom)
                variance[j, h] += v*(100*n/((n-m)*denom))**2

    for j, endpoint in enumerate(["BASE", "M10_R30_D10"]):
        for h, method in enumerate(["edge", "TF"]):
            values = effects[j, h]
            real = values[-1]
            draws = np.sort(values[:-1])
            mu = math.fsum(draws)/B
            sd = math.sqrt(math.fsum((draws-mu)**2)/(B-1))
            theoretical = math.sqrt(variance[j, h])
            if theoretical > 0:
                sd_errors.append(abs(sd/theoretical-1))
            tails = int(np.sum(np.abs(draws)+1e-10 >= abs(real)))
            p = (1+tails)/(B+1) if theoretical > 0 else None
            lo, hi = np.interp([.025*(B-1), .975*(B-1)], np.arange(B), draws)
            expected.append(dict(design=name, setting=endpoint, weighting=method, n_tf=len(cases),
                                 n_focus=total, n_ref=nref, blocks=len(strata), seed=seed,
                                 permutations=B, diff_pp=real, null_mean_pp=mu, null_sd_pp=sd,
                                 null_lo_pp=lo, null_hi_pp=hi, extreme=tails, p_two_sided=p))

ps = sorted(r["p_two_sided"] for r in expected if r["p_two_sided"] is not None)
actual = table(result)
check(len(actual) == len(expected) == 16, "检验总数")
for row, ref in zip(actual, expected):
    p = ref["p_two_sided"]
    ref["p_holm"] = None if p is None else max(min(1, (16-j)*v) for j, v in enumerate(ps) if v <= p)
    check(list(row) == list(ref) and None not in row.values(), "列名")
    for col, want in ref.items():
        value = row[col]
        if want is None:
            ok = value == "NA"
        elif isinstance(want, str):
            ok = value == want
        else:
            ok = math.isclose(float(value), want, rel_tol=0, abs_tol=2e-8)
        check(ok, (ref["design"], ref["setting"], ref["weighting"], col))
print("PASS 63D", len(expected), "tests", B, "draws, max SD relative error",
      f"{max(sd_errors, default=0):.2%}")
