"""核对模拟建库产物。参数为本次测试输出目录，检查通过后打印两个首位基因。"""
import sys
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
import pyarrow.feather as feather
from Bio import SeqIO
from ctxcore.rnkdb import FeatherRankingDatabase
from pyfaidx import Fasta

example = Path(__file__).resolve().parent
out = Path(sys.argv[1])
prefix = Path(sys.prefix).resolve()
if prefix != (example.parents[1] / ".pixi/envs/database").resolve():
    sys.exit("Python 没有使用当前项目的 database 环境。")

# 确认各依赖可导入，且没有借用个人目录或其他环境的包。
for name in ("numpy", "pandas", "pyarrow", "numba", "flatbuffers", "scipy",
             "Bio", "pyfaidx", "yaml", "ctxcore", "pkg_resources"):
    module = import_module(name)
    if not Path(module.__file__).resolve().is_relative_to(prefix):
        sys.exit(f"{name} 来自其他环境：{module.__file__}")

# 两种工具应读取到相同的输入，索引只写到临时目录。
fasta = example / "genes.fa"
genes = {record.id: str(record.seq) for record in SeqIO.parse(fasta, "fasta")}
with TemporaryDirectory() as tmp:
    with Fasta(str(fasta), indexname=str(Path(tmp) / "genes.fai"), as_raw=True) as seqs:
        if {k: seqs[k][:] for k in seqs.keys()} != genes:
            sys.exit("Biopython 与 pyfaidx 读取的序列不一致。")

# 排序库按下游 ctxcore 的方式打开，分数库同时读取两个方向。
rank_file = out / "test.genes_vs_motifs.rankings.feather"
score_file = out / "test.genes_vs_motifs.scores.feather"
reverse_file = out / "test.motifs_vs_genes.scores.feather"
for path in (rank_file, score_file, reverse_file):
    with path.open("rb") as f:
        if f.read(6) != b"ARROW1":
            sys.exit(f"不是 Feather v2 文件：{path}")

db = FeatherRankingDatabase(str(rank_file), name="test")
ranks = db.load_full()
scores = feather.read_feather(score_file).set_index("motifs")
reverse = feather.read_feather(reverse_file).set_index("genes")
pd.testing.assert_frame_equal(scores, reverse.T, check_names=False, check_exact=True)
expected = {"motif_A": "gene_A", "motif_B": "gene_B"}
for table in (ranks, scores):
    if (table.shape != (2, 4) or set(table.columns) != set(genes)
            or set(table.index) != set(expected) or not np.isfinite(table.to_numpy()).all()):
        sys.exit("矩阵大小、基因、motif 或数值不符合测试预期。")

# 每行应包含 0 到 3 的完整排名，0 对应唯一的最高分。
for motif, gene in expected.items():
    order = ranks.loc[motif].sort_values()
    values = scores.loc[motif, order.index].to_numpy()
    if order.tolist() != [0, 1, 2, 3] or np.any(np.diff(values) > 0):
        sys.exit(f"{motif} 排名不完整或与打分方向不一致。")
    if order.index[0] != gene or values[0] <= 0 or values[0] <= values[1]:
        sys.exit(f"{motif} 的首位基因不符合模拟数据预期。")
    print(f"{motif} -> {gene}   rank=0   score={values[0]:.2f}")

print(f"PASS  database 建库测试通过，2 个 motif × 4 个模拟基因。结果目录：{out}")
