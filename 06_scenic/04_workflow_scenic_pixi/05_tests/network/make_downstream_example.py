"""独立生成第 33 步及下游的教学输入。所有基因、分组和网络均为模拟数据。"""
import csv
from pathlib import Path

import loompy
import numpy as np

out = Path("05_tests/results/downstream/input")
if out.exists() or out.is_symlink():
    raise FileExistsError(f"{out} 已存在，复用教学输入即可。")
out.mkdir(parents=True)
rng = np.random.default_rng(19)
n = 144
cells = [f"mc{i:03d}" for i in range(n)]
organ = np.arange(n) // 36
kind = np.arange(n) // 6 % 3
rep = np.arange(n) // 18 % 2
with (out / "metacells.tsv").open("w") as f:
    tab = csv.writer(f, delimiter="\t", lineterminator="\n")
    tab.writerow(["metacell_id", "organ", "cell_type", "sample", "replicate", "is_unknown_cell_type", "n_cells"])
    for i, cell in enumerate(cells):
        group = f"Group{organ[i]+1}"
        name = f"Rep{rep[i]+1}"
        unknown = i % 23 == 0
        tab.writerow([cell, group, "unassigned" if unknown else f"Type{kind[i]+1}",
                      group + "_" + name, name, str(unknown).upper(), 20 + i % 5])

# 8 个有信号的集合和 1 个恒为零的集合。保留一个小集合和一个 TF 自身成员。
genes, counts, edges, ctx = [], [], [], []
for i in range(9):
    tf = f"TF{i+1:02d}"
    targets = [f"G{i+1:02d}_{j:02d}" for j in range(7 if i == 7 else 14)]
    genes.extend([tf] + targets)
    signal = rng.gamma(2, 2, n) + 15 * (organ == i % 4) + 8 * (kind == i % 3)
    values = rng.poisson(signal, size=(1 + len(targets), n))
    if i == 8:
        values[:] = 0
    counts.extend(values)
    pairs = [(g, round(10 / (j + 1), 6)) for j, g in enumerate(targets)]
    edges.extend((tf, g, w) for g, w in pairs)
    if i == 0:
        pairs.append((tf, 1.0))
    # 重叠成员分两行，测试合并和去重。权重有差别，能发现误用加权 AUCell。
    for k, group in enumerate((pairs[:10], pairs[4:])):
        context = "frozenset({'activating', 'simulation', 'top" + str(k + 1) + "'})"
        ctx.append([tf, f"toy_{i+1}_{k+1}", 0.12, 4.1 + k, 0, 1, "grade=demo synthetic",
                    context, repr(group), 23])
x = np.array(counts, dtype=float)
x = np.log1p(x * (10000 / x.sum(axis=0)))
loompy.create(str(out / "expression.loom"), x, {"Gene": np.array(genes)}, {"CellID": np.array(cells)})
with (out / "ctx_main.tsv").open("w") as f:
    tab = csv.writer(f, delimiter="\t", lineterminator="\n")
    tab.writerow(["", ""] + ["Enrichment"] * 8)
    tab.writerow(["", ""] + "AUC NES MotifSimilarityQvalue OrthologousIdentity Annotation Context TargetGenes RankAtMax".split())
    tab.writerow(["TF", "MotifID"] + [""] * 8)
    tab.writerows(ctx)
with (out / "adjacencies.tsv").open("w") as f:
    tab = csv.writer(f, delimiter="\t", lineterminator="\n")
    tab.writerow(["TF", "target", "importance"])
    tab.writerows(sorted(edges, key=lambda row: -row[-1]))
print(f"已生成 {out} 的模拟输入，{n} 列、9 个集合。只用于第 33 步及下游。")
