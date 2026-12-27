"""在新的测试目录内生成模拟 Loom 和 Feather v2 排名库。输入为输出目录名。"""
import sys
from importlib import import_module
from importlib.metadata import version
from pathlib import Path

import loompy
import numpy as np
import pandas as pd

# 先核对当前解释器和易受版本影响的依赖，再生成模拟数据。
prefix = Path(sys.prefix).resolve()
if prefix != (Path(__file__).resolve().parents[2] / ".pixi/envs/pyscenic").resolve():
    sys.exit("Python 没有使用当前项目的 pyscenic 环境。")
for name in ("pyscenic", "arboreto", "ctxcore", "dask", "distributed", "sklearn",
             "numpy", "pandas", "numba", "scipy", "pyarrow", "h5py", "loompy",
             "multiprocessing_on_dill", "umap", "pyscenic.plotting", "pkg_resources"):
    module = import_module(name)
    if not Path(module.__file__).resolve().is_relative_to(prefix):
        sys.exit(f"{name} 来自其他环境：{module.__file__}")
print(f"pySCENIC {version('pyscenic')}，Arboreto {version('arboreto')}，ctxcore {version('ctxcore')}")

out = Path(sys.argv[1])
out.mkdir()
rng = np.random.default_rng(42)

# 60 个模拟细胞分成 A、B、背景三组。每组对应 30 个高表达基因。
genes = (["TF_A"] + [f"A{i:02d}" for i in range(1, 30)]
         + ["TF_B"] + [f"B{i:02d}" for i in range(1, 30)]
         + [f"X{i:02d}" for i in range(30)])
cells = [f"cell{i:02d}" for i in range(60)]
expr = rng.uniform(0.1, 0.5, (90, 60))
for i in range(3):
    signal = rng.uniform(6, 10, 20)
    expr[i * 30:(i + 1) * 30, i * 20:(i + 1) * 20] += signal
loompy.create(str(out / "cells.loom"), expr.astype("float32"),
              {"Gene": np.array(genes)}, {"CellID": np.array(cells)})

# 每行是一条完整排名。两个预设 motif 分别优先匹配 A、B，18 个对照优先匹配背景。
motifs = ["motif_A", "motif_B"] + [f"control{i:02d}" for i in range(18)]
ranks = []
for group in [0, 1] + [2] * 18:
    priority = np.arange(90) // 30 != group
    order = np.argsort(priority + rng.random(90))
    ranks.append(np.argsort(order))
table = pd.DataFrame(ranks, columns=genes, dtype="int16")
table["motifs"] = motifs
table.to_feather(out / "toy.genes_vs_motifs.rankings.feather", version=2)
print("模拟数据已生成，90 个基因 × 60 个细胞，20 个 motif。")
