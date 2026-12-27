"""第 30 步独立复检。用第 17 步名单和第 23 步实际配对重建预期集合。"""
import csv
import sys
from collections import Counter
from pathlib import Path

import h5py

if len(sys.argv) != 4:
    sys.exit("用法：check_tfs.py expression.loom gene_filter.tsv 04_network/tfs/rice")
loom, filtered, out = map(Path, sys.argv[1:])
db = Path("02_database")


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


with h5py.File(loom, "r") as h:
    rows = h["row_attrs/Gene"].asstr()[:].tolist()
    if len(rows) != h["matrix"].shape[0] or len(set(rows)) != len(rows):
        sys.exit("矩阵行名或长度异常。")
genes = set(rows)
gf = read(filtered)
if [r["gene_id"] for r in gf if r["keep"] == "TRUE"] != rows:
    sys.exit("基因行顺序或保留规则不符。")

plant = set((db / "tf_mapping/planttfdb_tfs.txt").read_text().splitlines())
pairs = read(db / "cistarget_filtered/motif_annotations.tbl")
counts = Counter(r["gene_name"] for r in pairs)
exper = {r["gene_name"] for r in read(db / "cistarget_filtered/motif_annotations_experimental.tbl")}
candidates = sorted(r["gene_id"] for r in read(db / "tf_mapping/tf_genes.tsv"))
status = {r["gene_id"]: r["status"] for r in read(db / "database_validation/tf_coverage.tsv")}
want = genes & (plant | set(counts))
if len(want) < 2 or (out / "grn_tfs.txt").read_text().splitlines() != sorted(want):
    sys.exit("GRN 名单缺失、重复或纳入了额外的基因。")
audit = read(out / "tf_selection.tsv")
if [r["gene_id"] for r in audit] != candidates or len(set(candidates)) != len(candidates):
    sys.exit("候选表的行数或编号异常。")
for r in audit:
    g = r["gene_id"]
    if g not in genes:
        reason = "not_in_loom"
    elif g in plant:
        reason = "planttfdb"
    elif g in counts:
        reason = "main_annotation"
    else:
        reason = "outside_scope"
    expected = [str(int(g in plant)), str(counts[g]), status[g], str(int(g in genes)), str(int(g in want)), reason]
    if [r[k] for k in ("is_planttfdb", "motifs", "status", "in_loom", "use_grn", "reason")] != expected:
        sys.exit(f"去留依据错误 {g}")
print(f"PASS  30  genes {len(genes)}  TF {len(want)}  annotated {len(want & counts.keys())}  experimental {len(want & exper)}")
