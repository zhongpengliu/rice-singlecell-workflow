"""第 33 步独立复检。用 h5py、NumPy 和 ctx 成员并集逐块重建所有 AUC。"""
import csv
import sys
from ast import literal_eval
from collections import defaultdict
from pathlib import Path

import h5py
import numpy as np

if len(sys.argv) != 4:
    sys.exit("用法：check_aucell.py expression.loom ctx_main.tsv 04_network/aucell/rice")
loom, ctx, out = map(Path, sys.argv[1:])
csv.field_size_limit(16 * 1024 * 1024)
members = defaultdict(set)
with ctx.open() as f:
    rows = csv.reader(f, delimiter="\t")
    next(rows)
    if next(rows)[8] != "TargetGenes" or next(rows)[:2] != ["TF", "MotifID"]:
        sys.exit("ctx 表头不符。")
    for row in rows:
        context = row[7]
        if not context.startswith("frozenset(") or "activating" not in literal_eval(context[10:-1]):
            sys.exit("发现意外的调控类型。")
        members[row[0] + "(+)"].update(g for g, _ in literal_eval(row[8]))

with (out / "auc.csv").open() as f:
    rows = csv.reader(f)
    header = next(rows)
    data = list(rows)
if not members or header != ["Cell"] + sorted(members):
    sys.exit("AUC 列名、顺序或 regulon 数与完整 ctx 集合不符。")
obs = np.array([row[1:] for row in data], dtype=float)
if not np.isfinite(obs).all() or (obs < 0).any() or (obs > 1).any():
    sys.exit("AUC 超出范围。")

with h5py.File(loom, "r") as h:
    genes = h["row_attrs/Gene"].asstr()[:].tolist()
    cells = h["col_attrs/CellID"].asstr()[:].tolist()
    if (not cells or len(set(cells)) != len(cells) or len(set(genes)) != len(genes)
            or [row[0] for row in data] != cells or h["matrix"].shape != (len(genes), len(cells))):
        sys.exit("AUC 的 metacell 行与 Loom 不一致，或 Loom 标识重复。")
    pos = {name: i for i, name in enumerate(genes)}
    columns = [[pos[g] for g in members[name]] for name in header[1:]]
    # 同一种子决定并列顺序。排名从 0 开始，ctxcore 积分不含最末的那个名次。
    perm = np.random.RandomState(42).permutation(len(genes))
    limit = round(0.05 * len(genes))
    diff = 0
    for first in range(0, len(cells), 64):
        x = h["matrix"][:, first:first + 64].T
        if not np.isfinite(x).all() or (x < 0).any():
            sys.exit("Loom 有非有限或负表达值。")
        order = np.argsort(-x[:, perm], axis=1, kind="stable")
        ranks = np.empty_like(order)
        ranks[np.arange(len(x))[:, None], perm[order]] = np.arange(len(genes))
        for j, idx in enumerate(columns):
            area = np.maximum(limit - 1 - ranks[:, idx], 0).sum(axis=1)
            expected = area / (limit * len(idx))
            error = np.max(np.abs(obs[first:first + len(x), j] - expected))
            diff = max(diff, error)
            if error > 1e-12:
                sys.exit(f"{header[j+1]} 的 AUC 不符，块起点 {first + 1}，最大误差 {error}。")
print(f"PASS  33  metacells {len(cells)}  regulons {len(members)}  values {obs.size}  max_error {diff:.3g}")
