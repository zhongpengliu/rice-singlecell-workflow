"""独立核查 58B 的 bobyqa 复拟。仅用 NumPy 和 SciPy 求解截距模型，不读 R 模型对象。"""
from pathlib import Path
import os
import sys
import re

os.environ["OPENBLAS_NUM_THREADS"] = "1"  # 小矩阵单线程
import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize

if len(sys.argv) != 3 or sys.argv[1] not in ("labels", "samples", "nested", "no_flag") or not re.fullmatch(r"[A-Za-z0-9_-]+", sys.argv[2]):
    sys.exit("用法 check_reml.py 设计名 运行名")
design, run = sys.argv[1:]
tab = pd.read_table(Path("08_sample_audit/step58/fits") / design / run / "fits.tsv")
fits = tab[tab.method == "bobyqa"].set_index("regulon")
a = pd.read_csv("04_network/aucell/rice/auc.csv", index_col="Cell", float_precision="round_trip")
m = pd.read_table("03_expression/metacells/rice/metacells.tsv", index_col="metacell_id")
assert a.shape == (3522, 140) and a.index.is_unique and m.index.is_unique and set(m.index) == set(a.index)
assert fits.index.is_unique and list(fits.index) == list(a) and np.isfinite(a).all().all()
m = m.loc[a.index]
if design == "no_flag":
    m = m[m.organ != "Flag_Leaf"]
cell = m.cell_type.mask(m.is_unknown_cell_type, "Unknown")
if design == "nested":
    cell = m.organ + "/" + cell
sample = m.organ + "_" + m.replicate
assert (sample == m["sample"]).all()
groups = [m.organ, cell, m.replicate if design == "labels" else sample]

# 消去固定截距。Z 的三个独热编码块依次对应器官、细胞类型、重复单位。
blocks = [pd.get_dummies(g, dtype=float).to_numpy() for g in groups]
sizes = np.array([z.shape[1] for z in blocks])
n = len(m)
df = n - 1
z = np.hstack(blocks)
z -= z.mean(axis=0)
q, r = np.linalg.qr(z, mode="reduced")
eye = np.eye(len(r))
offsets = np.cumsum(sizes) - sizes
scale = sizes / n
Y = a.loc[m.index].to_numpy()
Y -= Y.mean(axis=0)

def estimate(y):
    """用三个非负方差比 d 拟合。对数参数能兼顾零边界和较大的方差。"""
    b = q.T @ y
    ss = y @ y
    residual = y - q @ b
    outside = residual @ residual

    def objective(t):
        d = np.expm1(t) * scale
        # 在 Z 的正交基上计算协方差，避免用两个很大的数相减求残差。
        v = eye + (r * np.repeat(d, sizes)) @ r.T
        factor = cho_factor(v)
        solution = cho_solve(factor, b)
        rss = outside + b @ solution
        obj = 2 * np.log(np.diag(factor[0])).sum() + df * np.log(rss / ss)
        # 方差边界只要求朝可行方向移动不会进一步降低目标值。
        trace = (r * cho_solve(factor, r)).sum(axis=0)
        grad = np.add.reduceat(trace - (r.T @ solution)**2 * df / rss, offsets)
        return obj, grad * (d + scale)

    # 16 只用于限制极端试探步长。若触及上界即停止，不能当作可接受解。
    result = minimize(objective, np.ones(3), jac=True, method="L-BFGS-B",
                      bounds=[(0, 16)] * 3, options=dict(ftol=1e-14, gtol=1e-9, maxls=80))
    assert result.success and max(result.x) < 16, (reg, result.message, result.x)
    d = np.expm1(result.x) * scale
    v = np.r_[d, 1.]
    reml = result.fun + np.log(n) + df * (np.log(2 * np.pi * ss / df) + 1)
    grad = np.where(result.x == 0, np.minimum(0, result.jac), result.jac)
    return v / v.sum(), reml, np.max(abs(grad)), np.sqrt(d) < 1e-4

type_term = "within_type" if design == "nested" else "cell_group"
unit_term = "replicate" if design == "labels" else "sample"
errors = []
n_boundary = 0
for j, (reg, row) in enumerate(fits.iterrows()):
    observed = row[["organ", "cell_type", "unit", "residual"]].to_numpy(dtype=float)
    if np.ptp(Y[:, j]) == 0:
        assert row.status == "CONSTANT" and np.isnan(observed).all()
        continue
    assert np.isfinite(observed).all() and row.unit_term == unit_term and row.type_term == type_term
    expected, reml, grad, zero = estimate(Y[:, j])
    boundary = "+".join(np.array(["organ", type_term, unit_term])[zero]) or "none"
    n_boundary += int(zero.any())
    assert row.status == ("BOUNDARY" if zero.any() else "REGULAR"), reg
    delta = max(abs(observed - expected))
    diff = abs(row.reml - reml)
    errors.append((delta, diff, grad))
    if not (row.boundary == boundary and delta < 1e-4 and diff < 1e-5 and grad < 1e-4):
        raise ValueError((reg, row.boundary, boundary, delta, diff, grad))
assert len(errors) == 139
print("max abs fraction difference, abs REML difference, projected gradient", np.max(errors, axis=0))
print("PASS 58B independent REML", design, len(errors), "models,", n_boundary, "boundary")
