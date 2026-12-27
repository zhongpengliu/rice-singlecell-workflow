"""第 30 步。按基因编号取交集，输出 grn_tfs.txt 和候选 TF 的去留依据。"""
import argparse
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import pandas as pd

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("loom", type=Path)
parser.add_argument("gene_filter", type=Path, help="第 27 步 gene_filter.tsv")
parser.add_argument("out", type=Path, help="例如 04_network/tfs/rice")
args = parser.parse_args()
if args.out.exists() or args.out.is_symlink():
    sys.exit(f"{args.out} 已存在，请单独复检或换运行名。")

# 先核对导出矩阵行名，防止把旧版 LOC-Os 与本版 LOC_Os 混用。
with h5py.File(args.loom, "r") as h:
    genes = h["row_attrs/Gene"].asstr()[:].tolist()
    if len(genes) != h["matrix"].shape[0] or len(set(genes)) != len(genes):
        sys.exit("Loom 的基因行数或编号异常。")
g = pd.read_csv(args.gene_filter, sep="\t", dtype=str, keep_default_na=False)
if (not g.keep.isin(["TRUE", "FALSE"]).all() or not g.gene_id.is_unique
        or g.loc[g.keep == "TRUE", "gene_id"].tolist() != genes):
    sys.exit("Loom 基因行与第 27 步保留行不一致。")

# 采用 PlantTFDB 与正式主注释表的并集作为调控因子候选。全部基因仍可作为靶基因。
tab = pd.read_csv("02_database/database_validation/tf_coverage.tsv", sep="\t", keep_default_na=False)
if (not tab.gene_id.is_unique or not tab.is_planttfdb.isin([0, 1]).all()
        or (tab.motifs != tab.A_pairs + tab.B_pairs + tab.C_pairs).any()):
    sys.exit("请复检第 24 步的候选表。")
tab = tab[["gene_id", "is_planttfdb", "motifs", "status"]].sort_values("gene_id")
tab["in_loom"] = tab.gene_id.isin(genes).astype(int)
eligible = (tab.is_planttfdb == 1) | (tab.motifs > 0)
tab["use_grn"] = (eligible & (tab.in_loom == 1)).astype(int)
tab["reason"] = "planttfdb"
tab.loc[tab.is_planttfdb == 0, "reason"] = "main_annotation"
tab.loc[~eligible, "reason"] = "outside_scope"
tab.loc[tab.in_loom == 0, "reason"] = "not_in_loom"
tfs = tab.loc[tab.use_grn == 1, "gene_id"]
if len(tfs) < 2:
    sys.exit("可用 TF 不足两个，请先核对物种、编号和表达过滤。")

args.out.parent.mkdir(parents=True, exist_ok=True)
with TemporaryDirectory(dir=args.out.parent) as tmp:
    folder = Path(tmp) / "result"
    folder.mkdir()
    tfs.to_csv(folder / "grn_tfs.txt", index=False, header=False)
    tab.to_csv(folder / "tf_selection.tsv", index=False, sep="\t")
    subprocess.run(["mv", "-nT", "--", folder, args.out], check=True)
    if folder.exists():
        sys.exit("同名结果已存在，未覆盖。")
print(f"GRN TF {len(tfs)}，其中主表可注释 {sum((tab.use_grn == 1) & (tab.motifs > 0))}。请复检 {args.out}。")
