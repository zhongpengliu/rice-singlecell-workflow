"""检查一项模拟测试的输出。参数为测试项和运行目录，不写入文件。"""
import sys
from ast import literal_eval
from pathlib import Path

import numpy as np
import pandas as pd

step = sys.argv[1]
run = Path(sys.argv[2])
out = run / step
targets = {f"TF_{x}": {f"TF_{x}"} | {f"{x}{i:02d}" for i in range(1, 30)} for x in "AB"}

if step in ("grn", "dask"):
    # 此模拟输入有 2 个 TF 和 90 个基因，排除自连后有 178 个有向组合。
    genes = targets["TF_A"] | targets["TF_B"] | {f"X{i:02d}" for i in range(30)}
    expected = {(tf, gene) for tf in targets for gene in genes if tf != gene}
    edges = pd.read_csv(out / "grn.tsv", sep="\t").set_index(["TF", "target"])
    if not edges.index.is_unique or set(edges.index) != expected:
        sys.exit("GRN 存在重复、缺失或多余的模拟关系。")
    if not np.isfinite(edges.importance).all() or (edges.importance <= 0).any():
        sys.exit("GRN 的重要性权重应为有限正数。")
    if step == "dask":
        main = pd.read_csv(run / "grn/grn.tsv", sep="\t").set_index(["TF", "target"])
        pd.testing.assert_frame_equal(edges.sort_index(), main.sort_index(), check_exact=True)
    detail = "178 条候选关系" if step == "grn" else "178 条候选关系及权重与 grn 一致"

elif step == "ctx":
    # 同一 TF 和 motif 可在多条模块记录中出现。核对配对、显著性及保留的基因。
    table = pd.read_csv(out / "ctx.tsv", sep="\t", header=[0, 1], index_col=[0, 1])["Enrichment"]
    if set(table.index) != {("TF_A", "motif_A"), ("TF_B", "motif_B")}:
        sys.exit("ctx 的 TF 与 motif 配对不符合预期。")
    if not np.isfinite(table.NES).all() or (table.NES < 3.0).any():
        sys.exit("ctx 富集分数不符合预期。")
    for (tf, motif), row in table.iterrows():
        members = literal_eval(row.TargetGenes)
        if len(members) != 30 or {gene for gene, weight in members} != targets[tf]:
            sys.exit(f"{tf} 与 {motif} 的调控子成员不符合预期。")
    detail = f"{len(table)} 条模块记录，2 组 TF 与 motif 配对，每组 30 个基因"

elif step == "aucell":
    # 前 20 个细胞仅 A 活跃，中间 20 个仅 B 活跃，最后 20 个是背景。
    auc = pd.read_csv(out / "auc.csv", index_col=0)
    cells = [f"cell{i:02d}" for i in range(60)]
    columns = ["TF_A(+)", "TF_B(+)"]
    if auc.shape != (60, 2) or set(auc.index) != set(cells) or set(auc.columns) != set(columns):
        sys.exit("AUCell 的细胞或调控子名称不符合预期。")
    expected = np.zeros((60, 2))
    expected[:20, 0] = 0.05
    expected[20:40, 1] = 0.05
    if not np.allclose(auc.loc[cells, columns], expected, rtol=0, atol=1e-7):
        sys.exit("模拟细胞的 AUC 数值或分组方向不符合预期。")
    detail = "60 个细胞 × 2 个调控子，120 个 AUC 与预设值一致"
else:
    sys.exit("未知测试项。")

print(f"PASS  {step}  {detail}。结果目录：{out}")
