"""第 42 步。在完整 GRN 边表中查找每个 regulon 成员的原始重要性。"""
import csv
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

if len(sys.argv) != 4:
    sys.exit("用法：42_importance.py 第34步目录 adjacencies.tsv 输出目录")
ref, grn, out = map(Path, sys.argv[1:])
if out.exists() or out.is_symlink():
    sys.exit(f"{out} 已存在，请复检或换新目录。")
members = pd.read_csv(ref / "members.tsv", sep="\t", keep_default_na=False)
summary = pd.read_csv(ref / "regulons.tsv", sep="\t", keep_default_na=False)
key = ["TF", "target"]
if members.empty or members.duplicated(key).any() or summary.TF.duplicated().any():
    sys.exit("成员表为空或 TF 与基因配对重复。")

# 全量 GRN 可能有上千万行。逐行读，只保存需要的边。用二元组，避免拼接编号产生歧义。
wanted = set(zip(members.TF, members.target))
found = {}
with grn.open() as f:
    rows = csv.reader(f, delimiter="\t")
    if next(rows) != ["TF", "target", "importance"]:
        sys.exit("GRN 表头不符。")
    for tf, target, score in rows:
        pair = (tf, target)
        if pair in wanted:
            if pair in found or tf == target or not 0 < float(score) < float("inf"):
                sys.exit(f"重复、自环或权重异常 {pair}")
            found[pair] = float(score)

members["importance"] = [found.get((tf, g)) for tf, g in zip(members.TF, members.target)]
members["in_gmt"] = members.TF.map(summary.set_index("TF").in_gmt)
nonself = members.TF != members.target
if (members.in_gmt.isna().any() or not (members.is_self == (~nonself).astype(int)).all()
        or not np.allclose(members.loc[nonself, "importance"], members.loc[nonself, "weight"],
                           rtol=1e-10, atol=1e-12)):
    sys.exit("非自身边缺失或权重与 ctx 不一致，请确认 GRN 批次。")
by_tf = members.groupby("TF").importance.agg(["size", "count", "min", "median", "max"])
by_tf.columns = ["n_members", "n_edges", "min", "median", "max"]
by_tf["in_gmt"] = summary.set_index("TF").in_gmt
out.parent.mkdir(parents=True, exist_ok=True)
with TemporaryDirectory(dir=out.parent) as tmp:
    folder = Path(tmp) / "result"
    folder.mkdir()
    members.to_csv(folder / "tf_target.tsv", sep="\t", index=False, na_rep="NA")
    by_tf.to_csv(folder / "by_tf.tsv", sep="\t", na_rep="NA")
    subprocess.run(["mv", "-nT", "--", folder, out], check=True)
    if folder.exists():
        sys.exit("输出目录已存在，未覆盖。")
print(f"已保存 {out}。配对 {len(members)}，非自身 GRN 边 {len(found)}，自身成员 {sum(~nonself)}。")
