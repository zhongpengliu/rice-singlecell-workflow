#!/usr/bin/env python3
"""05-1：对已验收的种子 42 边表做 cisTarget 富集和 regulon 剪枝。在 pySCENIC 0.12.1 容器内运行。"""
import hashlib
import os
import socket
import subprocess
import sys
import time
from pathlib import Path

import loompy
import pyarrow.feather as ft
import yaml
import argparse

def md5(p: Path, chunk: int = 1 << 20) -> str:
    h = hashlib.md5()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(chunk), b""):
            h.update(b)
    return h.hexdigest()


def now() -> str:
    return time.strftime("%Y-%m-%d %H:%M:%S %Z")


ap = argparse.ArgumentParser()
ap.add_argument("--config", required=True, type=Path)
cfg = yaml.safe_load(ap.parse_args().config.open(encoding="utf-8"))
P = cfg["parameters"]["ctx"]
inp = cfg["inputs"]
out_root = Path(cfg["outputs"]["ctx"])
run_tag = P["run_tag"]
outdir = out_root / run_tag
outfile = outdir / "02_ctx_regulons.tsv"
tmp_out = outdir / "02_ctx_regulons.tmp.tsv"
info = outdir / "run_info.txt"

if outfile.exists() and outfile.stat().st_size > 0:
    sys.exit(f"正式输出已存在，拒绝覆盖：{outfile}")
if outdir.exists() and any(outdir.iterdir()):
    sys.exit(f"输出目录已存在且非空：{outdir}")

adj = Path(inp["adjacencies"])
rankings = Path(inp["rankings"])
ann = Path(inp["annotations"])
loom_p = Path(inp["grn_loom"])
for p, label in ((adj, "边表"), (rankings, "排序库"), (ann, "motif 注释"), (loom_p, "loom")):
    if not p.is_file() or p.stat().st_size == 0:
        sys.exit(f"{label} 不存在或为空：{p}")

outdir.mkdir(parents=True, exist_ok=True)

print(f"start {now()} host={socket.gethostname()} run_tag={run_tag}", flush=True)
print(f"adjacencies={adj}", flush=True)
print(f"rankings={rankings}", flush=True)
print(f"annotations={ann}", flush=True)
print(f"loom={loom_p}", flush=True)
print(
    "ctx params: mode={mode} num_workers={num_workers} "
    "min_orthologous_identity={min_orthologous_identity} "
    "max_similarity_fdr={max_similarity_fdr} rank_threshold={rank_threshold} "
    "auc_threshold={auc_threshold} nes_threshold={nes_threshold} "
    "thresholds={thresholds} top_n_targets={top_n_targets} "
    "top_n_regulators={top_n_regulators} min_genes={min_genes} "
    "mask_dropouts={mask_dropouts} all_modules={all_modules} no_pruning={no_pruning}".format(**P),
    flush=True,
)

print("preflight: loading loom / rankings / annotations / adjacency header", flush=True)
with loompy.connect(str(loom_p), mode="r", validate=False) as ds:
    genes = [str(g) for g in ds.ra["Gene"]]
    n_cells = ds.shape[1]
gene_set = set(genes)
print(f"loom genes={len(genes)} metacells={n_cells}", flush=True)

tbl = ft.read_table(str(rankings), columns=None)
rank_cols = tbl.column_names
if "motifs" not in rank_cols:
    sys.exit(f"排序库缺少 motifs 列：{rank_cols[:8]}")
rank_genes = set(c for c in rank_cols if c != "motifs")
rank_motifs = set(map(str, tbl.column("motifs").to_pylist()))
del tbl
missing_genes = gene_set - rank_genes
print(
    f"rankings genes={len(rank_genes)} motifs={len(rank_motifs)} "
    f"loom∩rankings={len(gene_set & rank_genes)} loom_only={len(missing_genes)}",
    flush=True,
)
if missing_genes:
    sys.exit(f"{len(missing_genes)} 个 loom 基因不在排序库中，例如 {sorted(list(missing_genes))[:5]}")

header = None
ann_tf, ann_motifs = set(), set()
with ann.open(encoding="utf-8") as f:
    for i, line in enumerate(f):
        if i == 0:
            header = line.lstrip("#").rstrip("\n").split("\t")
            continue
        if line.strip():
            d = dict(zip(header, line.rstrip("\n").split("\t")))
            ann_tf.add(d["gene_name"])
            ann_motifs.add(d["motif_id"])
missing_motifs = ann_motifs - rank_motifs
print(
    f"annotations TF={len(ann_tf)} motifs={len(ann_motifs)} "
    f"ann_TF_in_loom={len(ann_tf & gene_set)} ann_motifs_in_rankings={len(ann_motifs & rank_motifs)}",
    flush=True,
)
if missing_motifs:
    sys.exit(f"{len(missing_motifs)} 个注释 motif 不在排序库中")

with adj.open(encoding="utf-8") as f:
    adj_header = f.readline().rstrip("\n").split("\t")
if adj_header != ["TF", "target", "importance"]:
    sys.exit(f"边表表头异常：{adj_header}")

cmd = [
    "pyscenic", "ctx",
    str(adj),
    str(rankings),
    "--annotations_fname", str(ann),
    "--expression_mtx_fname", str(loom_p),
    "--mode", str(P["mode"]),
    "--num_workers", str(int(P["num_workers"])),
    "--min_orthologous_identity", str(P["min_orthologous_identity"]),
    "--max_similarity_fdr", str(P["max_similarity_fdr"]),
    "--rank_threshold", str(int(P["rank_threshold"])),
    "--auc_threshold", str(P["auc_threshold"]),
    "--nes_threshold", str(P["nes_threshold"]),
    "--thresholds", *[str(x) for x in P["thresholds"]],
    "--top_n_targets", *[str(int(x)) for x in P["top_n_targets"]],
    "--top_n_regulators", *[str(int(x)) for x in P["top_n_regulators"]],
    "--min_genes", str(int(P["min_genes"])),
    "--output", str(tmp_out),
]
if P.get("mask_dropouts"):
    cmd.append("--mask_dropouts")
if P.get("all_modules"):
    cmd.append("--all_modules")
if P.get("no_pruning"):
    cmd.append("--no_pruning")

print("command:", " ".join(cmd), flush=True)
t0 = time.time()
subprocess.run(cmd, check=True)
elapsed = time.time() - t0
if not tmp_out.exists() or tmp_out.stat().st_size == 0:
    sys.exit("ctx 输出为空")
tmp_out.replace(outfile)
n_lines = sum(1 for _ in outfile.open(encoding="utf-8"))
print(f"finished elapsed_sec={elapsed:.1f} output={outfile} bytes={outfile.stat().st_size} lines={n_lines}", flush=True)

info.write_text(
    "\t".join([
        "run_tag", "seed_ref", "mode", "num_workers",
        "min_orthologous_identity", "max_similarity_fdr",
        "host", "elapsed_sec", "output_bytes", "output_lines",
        "adjacencies", "adjacencies_md5", "rankings", "rankings_md5",
        "annotations", "annotations_md5", "loom", "loom_md5",
        "command",
    ]) + "\n" + "\t".join([
        run_tag,
        str(P.get("seed_ref", "")),
        str(P["mode"]),
        str(P["num_workers"]),
        str(P["min_orthologous_identity"]),
        str(P["max_similarity_fdr"]),
        socket.gethostname(),
        f"{elapsed:.1f}",
        str(outfile.stat().st_size),
        str(n_lines),
        str(adj),
        md5(adj),
        str(rankings),
        md5(rankings),
        str(ann),
        md5(ann),
        str(loom_p),
        md5(loom_p),
        " ".join(cmd),
    ]) + "\n",
    encoding="utf-8",
)
print(f"end {now()} run_info={info}", flush=True)
