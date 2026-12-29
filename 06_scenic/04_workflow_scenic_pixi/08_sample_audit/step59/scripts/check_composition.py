"""59A 独立复检。直接读取第 25 步细胞名单、26 步逐细胞映射和 57 步样本来源。"""
import numpy as np
import pandas as pd
from audit_tables import root, mc, run_name, verify

out = root / "composition" / run_name()
cells = pd.read_table("03_expression/single_cell/rice/cells.tsv", index_col="cell_id")
links = pd.read_table(mc / "cell_to_metacell.tsv", index_col="cell_id")
meta = pd.read_table(mc / "metacells.tsv", index_col="metacell_id")
sample = pd.read_table("08_sample_audit/sources/rice/samples.tsv", index_col="sample")
assert len(cells) == 115395 and cells.index.is_unique and links.index.is_unique
assert len(meta) == 3522 and meta.index.is_unique and set(meta.index) == set(links.metacell_id)
assert set(cells.index) == set(links.index) and len(sample) == 16 and sample.index.is_unique
links = links.loc[cells.index]
key = ["organ", "sample", "replicate"]
for col in key + ["cell_type"]:
    assert cells[col].equals(links[col])
    assert np.array_equal(links[col], meta.loc[links.metacell_id, col])
for col in ["organ", "replicate"]:
    assert np.array_equal(cells[col], sample.loc[cells["sample"], col])
assert links.groupby("metacell_id").size().equals(meta.n_cells.sort_index())

totals = links.groupby(key).agg(n_cells=("metacell_id","size"), n_mc=("metacell_id","nunique"),
                                n_types=("cell_type","nunique")).reset_index()
g = links.groupby(key + ["cell_type"]).agg(n_cells=("metacell_id","size"),
                                           n_mc=("metacell_id","nunique")).reset_index()
assert len(totals) == 16 and len(g) == 112
assert (g.groupby(["organ","cell_type"]).replicate.nunique() == 2).all()
g["is_unknown_cell_type"] = g.cell_type.str.endswith("-unknown")
g["small_pair"] = g.groupby(["organ","cell_type"]).n_mc.transform("min") < 3
g["cell_share"] = g.n_cells / g.groupby("sample").n_cells.transform("sum")
g["mc_share"] = g.n_mc / g.groupby("sample").n_mc.transform("sum")
g["mc_minus_cell_pp"] = (g.mc_share - g.cell_share) * 100
verify(out / "samples.tsv", totals, key)
verify(out / "composition.tsv", g, key + ["cell_type"])
print("PASS 59A independent", len(cells), "cells,", len(meta), "metacells,", len(g), "groups")
