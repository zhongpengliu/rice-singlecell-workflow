"""参数为 R 测试结果目录。用 pySCENIC 读 Loom，以 Feather 逐项核对。"""
import sys
from pathlib import Path

import numpy as np
import pyarrow.feather as feather
from pyscenic.cli.utils import load_exp_matrix

if len(sys.argv) != 2:
    sys.exit("请传入 R 测试结果目录，例如 05_tests/results/r/run_01。")
source = Path(sys.argv[1])
if not all((source / f).is_file() for f in ("counts.feather", "counts.loom")):
    sys.exit(f"{source} 缺少文件，请先确认 R 测试已经通过。")
prefix = Path(__file__).resolve().parents[2] / ".pixi/envs/pyscenic"
if Path(sys.prefix).resolve() != prefix.resolve():
    sys.exit("请使用当前项目的 pyscenic 环境。")

counts = feather.read_feather(source / "counts.feather").set_index("CellID")
loom = load_exp_matrix(str(source / "counts.loom"))
cells = [f"cell{i:02d}" for i in range(1, 49)]
genes = [f"gene{i:03d}" for i in range(1, 121)]
for table in (counts, loom):
    if table.index.tolist() != cells or table.columns.tolist() != genes:
        sys.exit("基因名、细胞名或矩阵方向不符合预期。")
if not np.array_equal(loom.to_numpy(), counts.to_numpy()):
    sys.exit("Loom 和 Feather 的计数不一致。")
print(f"PASS  pySCENIC 读回 48 个细胞 × 120 个基因，{loom.size} 个计数一致。")
