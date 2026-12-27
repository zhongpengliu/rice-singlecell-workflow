"""第 29 步。用 pySCENIC 的实际入口读回，检查转置、标识和逐列统计。"""
import csv
import re
import sys
from pathlib import Path

import h5py
import numpy as np
from pyscenic.cli.utils import load_exp_matrix

if len(sys.argv) != 3 or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", sys.argv[2]):
    sys.exit("用法：check_loom_reader.py 03_expression/normalized/rice rice")
path = Path("03_expression/loom") / sys.argv[2] / "expression.loom"
with (Path(sys.argv[1]) / "normalization.tsv").open() as f:
    info = list(csv.DictReader(f, delimiter="\t"))

# 读取器返回 metacell × 基因。再逐块与磁盘上的基因 × metacell 对照。
expr = load_exp_matrix(str(path))
if (expr.empty or not expr.index.is_unique or not expr.columns.is_unique
        or expr.index.tolist() != [r["metacell_id"] for r in info]):
    sys.exit("metacell 编号、顺序或矩阵维度异常。")
with h5py.File(path, "r") as h:
    raw = h["matrix"]
    if (raw.shape != expr.shape[::-1] or raw.dtype.kind != "f" or raw.dtype.itemsize != 8
            or h["row_attrs/Gene"].asstr()[:].tolist() != expr.columns.tolist()
            or any(not str(g).strip() for g in expr.columns)):
        sys.exit("基因名、矩阵类型或方向异常。")
    for start in range(0, len(info), 64):
        rows = info[start:start + 64]
        x = expr.iloc[start:start + len(rows)].to_numpy()
        if not np.array_equal(x, raw[:, start:start + len(rows)].T) or not np.isfinite(x).all() or (x < 0).any():
            sys.exit(f"读取数值异常，起始行为 {start + 1}。")
        if not np.array_equal(np.count_nonzero(x, axis=1), [int(r["n_genes_kept"]) for r in rows]):
            sys.exit("检出基因数不符。")
        if not np.allclose(np.expm1(x).sum(axis=1), [float(r["cp10k_sum"]) for r in rows], rtol=0, atol=1e-7):
            sys.exit("还原的 CP10K 合计不符，请检查是否重复归一化。")
print(f"PASS  29  pySCENIC  metacells {len(expr)}  genes {len(expr.columns)}")
