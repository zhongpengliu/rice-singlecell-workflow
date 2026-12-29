"""第 59 步的 Python 复检只共用文件读取和逐键比对，不调用处理脚本。"""
from pathlib import Path
import re
import sys

import numpy as np
import pandas as pd

root = Path("08_sample_audit/step59")
mc = Path("03_expression/metacells/rice")

def run_name():
    if len(sys.argv) != 2 or not re.fullmatch(r"[A-Za-z0-9_-]+", sys.argv[1]):
        sys.exit("请给出第 59 步运行名")
    return sys.argv[1]

def verify(path, expected, keys, tol=1e-10):
    actual = pd.read_table(path)
    assert set(actual.columns) == set(expected.columns), path
    for x in (actual, expected):
        assert not x[keys].isna().any().any() and not x.duplicated(keys).any(), path
    pd.testing.assert_frame_equal(actual[expected.columns].set_index(keys).sort_index(),
                                  expected.set_index(keys).sort_index(), check_dtype=False,
                                  check_exact=False, rtol=1e-10, atol=tol, obj=str(path))

def read_auc():
    a = pd.read_csv("04_network/aucell/rice/auc.csv", index_col="Cell", float_precision="round_trip")
    m = pd.read_table(mc / "metacells.tsv", index_col="metacell_id")
    assert m.index.is_unique and a.index.is_unique and set(m.index) == set(a.index)
    assert a.shape == (3522, 140) and np.isfinite(a).all().all() and a.min().min() >= 0 and a.max().max() <= 1
    assert m.n_cells.sum() == 115395 and (m["sample"] == m.organ+"_"+m.replicate).all()
    assert (m.is_unknown_cell_type == m.cell_type.str.endswith("-unknown")).all()
    m = m.loc[a.index]
    m["cell_group"] = m.cell_type.mask(m.is_unknown_cell_type, "Unknown")
    return a, m
