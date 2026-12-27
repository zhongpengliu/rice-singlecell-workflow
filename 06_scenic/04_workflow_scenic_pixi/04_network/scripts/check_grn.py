"""第 31 步独立复检。分块检查全部边，再绕过 Dask 单独拟合固定靶基因。"""
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from arboreto.core import EARLY_STOP_WINDOW_LENGTH, SGBM_KWARGS, infer_partial_network

if len(sys.argv) != 4:
    sys.exit("用法：check_grn.py expression.loom grn_tfs.txt 04_network/grn/rice")
loom, tf_path, out = map(Path, sys.argv[1:])
tfs = tf_path.read_text().splitlines()
with h5py.File(loom, "r") as h:
    genes = h["row_attrs/Gene"].asstr()[:].tolist()
    if len(genes) != h["matrix"].shape[0] or len(set(genes)) != len(genes):
        sys.exit("Loom 行名异常。")
    if len(tfs) < 2 or len(set(tfs)) != len(tfs) or not set(tfs) <= set(genes):
        sys.exit("TF 编号异常。")
    # 与 Arboreto 保持相同的自变量顺序。独立读取原始矩阵，不读取其他网络。
    tf_set = set(tfs)
    names = [g for g in genes if g in tf_set]
    matrix = h["matrix"][:].T
    predictors = matrix[:, [i for i, g in enumerate(genes) if g in tf_set]]

# 检查正权重、排序、自环、编号和跨块重复。每个编号对只用一个布尔值。
seen = np.zeros((len(tfs), len(genes)), dtype=bool)
sample = list(dict.fromkeys([names[0], genes[len(genes) // 2], genes[-1]]))
saved = {g: {} for g in sample}
last = np.inf
for part in pd.read_csv(out / "adjacencies.tsv", sep="\t", keep_default_na=False,
                        chunksize=300000, float_precision="round_trip"):
    if list(part) != ["TF", "target", "importance"] or part.empty:
        sys.exit("边表列名不符或为空。")
    scores = part.importance.to_numpy(dtype=float)
    if (not np.isfinite(scores).all() or scores.min() <= 0 or scores[0] > last
            or (np.diff(scores) > 0).any() or (part.TF == part.target).any()):
        sys.exit("发现异常权重、顺序错误或自环。")
    last = scores[-1]
    i = pd.Index(tfs).get_indexer(part.TF)
    j = pd.Index(genes).get_indexer(part.target)
    if (i < 0).any() or (j < 0).any() or seen[i, j].any() or part.duplicated(["TF", "target"]).any():
        sys.exit("发现陌生 TF、陌生靶基因或重复边。")
    seen[i, j] = True
    for tf, gene, weight in part[part.target.isin(sample)].itertuples(index=False, name=None):
        saved[gene][tf] = weight
missing = np.flatnonzero(~seen.any(axis=0))
if len(missing):
    sys.exit(f"{len(missing)} 个靶基因缺少正权重边。请检查常量列或回归失败，例如 {genes[missing[0]]}。")

# 用相同的 GBM 参数和种子重算这几个目标的全部边，含作为靶基因的 TF。
for g in sample:
    fit = infer_partial_network("GBM", SGBM_KWARGS, predictors, names, g, matrix[:, genes.index(g)],
                                early_stop_window_length=EARLY_STOP_WINDOW_LENGTH, seed=42)
    if set(fit.TF) != set(saved[g]) or not np.allclose(
            fit.importance, [saved[g][t] for t in fit.TF], rtol=1e-10, atol=1e-12):
        sys.exit(f"{g} 的独立回归与候选边表不符。")
print(f"PASS  31  edges {seen.sum()}  TF {seen.any(axis=1).sum()}/{len(tfs)}  targets {len(genes)}  refit {len(sample)}")
