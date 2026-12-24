#!/usr/bin/env python3
"""06-1：对已验收的 ctx regulon 表做 AUCell 评分。在 pySCENIC 0.12.1 容器内运行。

输入是完整 ctx TSV，不套用 GMT 导出时的最小靶基因数筛选（与 v1 一致）。
"""
import hashlib
import socket
import subprocess
import sys
import time
from pathlib import Path

import loompy
import yaml
import argparse


def md5(p, chunk=1 << 20):
    h = hashlib.md5()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(chunk), b""):
            h.update(b)
    return h.hexdigest()


def now():
    return time.strftime("%Y-%m-%d %H:%M:%S %Z")


ap = argparse.ArgumentParser()
ap.add_argument("--config", required=True, type=Path)
cfg = yaml.safe_load(ap.parse_args().config.open(encoding="utf-8"))
P = cfg["parameters"]["aucell"]
inp = cfg["inputs"]
out_root = Path(cfg["outputs"]["aucell"])
run_tag = P["run_tag"]
outdir = out_root / run_tag
outfile = outdir / "03_metacells_regulon_AUC.csv"
tmp_out = outdir / "03_metacells_regulon_AUC.tmp.csv"
info = outdir / "run_info.txt"

if outfile.exists() and outfile.stat().st_size > 0:
    sys.exit("正式输出已存在，拒绝覆盖：%s" % outfile)
if outdir.exists() and any(outdir.iterdir()):
    sys.exit("输出目录已存在且非空：%s" % outdir)

loom_p = Path(inp["grn_loom"])
ctx_p = Path(inp["ctx_regulons"])
for p, label in ((loom_p, "loom"), (ctx_p, "ctx regulon 表")):
    if not p.is_file() or p.stat().st_size == 0:
        sys.exit("%s 不存在或为空：%s" % (label, p))

outdir.mkdir(parents=True, exist_ok=True)

print("start %s host=%s run_tag=%s" % (now(), socket.gethostname(), run_tag), flush=True)
print("loom=%s" % loom_p, flush=True)
print("ctx_regulons=%s" % ctx_p, flush=True)
print("aucell params: num_workers=%s seed=%s" % (P["num_workers"], P["seed"]), flush=True)

print("preflight: loading loom / ctx header", flush=True)
with loompy.connect(str(loom_p), mode="r", validate=False) as ds:
    genes = [str(g) for g in ds.ra["Gene"]]
    n_cells = ds.shape[1]
print("loom genes=%d metacells=%d" % (len(genes), n_cells), flush=True)

with ctx_p.open(encoding="utf-8") as f:
    h1 = f.readline()
    h2 = f.readline()
    h3 = f.readline()
    if "AUC" not in h2 or not h3.startswith("TF\tMotifID"):
        sys.exit("ctx 表头异常")
    n_ctx_rows = sum(1 for line in f if line.strip())
print("ctx data rows=%d" % n_ctx_rows, flush=True)
if n_ctx_rows < 1:
    sys.exit("ctx 表没有数据行")

cmd = [
    "pyscenic", "aucell",
    str(loom_p),
    str(ctx_p),
    "--num_workers", str(int(P["num_workers"])),
    "--seed", str(int(P["seed"])),
    "--output", str(tmp_out),
]
print("command:", " ".join(cmd), flush=True)
t0 = time.time()
subprocess.run(cmd, check=True)
elapsed = time.time() - t0
if not tmp_out.exists() or tmp_out.stat().st_size == 0:
    sys.exit("AUCell 输出为空")
tmp_out.replace(outfile)
n_lines = sum(1 for _ in outfile.open(encoding="utf-8"))
print("finished elapsed_sec=%.1f output=%s bytes=%d lines=%d" % (
    elapsed, outfile, outfile.stat().st_size, n_lines), flush=True)

# light shape check: header + one row per metacell
with outfile.open(encoding="utf-8") as f:
    header = f.readline().rstrip("\n").split(",")
n_regs = max(len(header) - 1, 0)
n_rows = n_lines - 1
print("csv cells=%d regulons=%d header0=%s" % (n_rows, n_regs, header[0] if header else ""), flush=True)
if header and header[0] != "Cell":
    sys.exit("AUCell 表头第一列不是 Cell：%s" % header[:3])
if n_rows != n_cells:
    sys.exit("AUCell 行数 %d 与 loom metacell 数 %d 不一致" % (n_rows, n_cells))
if n_regs < 1:
    sys.exit("AUCell 没有 regulon 列")

info.write_text(
    "\t".join([
        "run_tag", "seed", "num_workers",
        "host", "elapsed_sec", "output_bytes", "output_lines",
        "n_metacells", "n_regulons",
        "loom", "loom_md5", "ctx_regulons", "ctx_md5",
        "command",
    ]) + "\n" + "\t".join([
        run_tag,
        str(P["seed"]),
        str(P["num_workers"]),
        socket.gethostname(),
        "%.1f" % elapsed,
        str(outfile.stat().st_size),
        str(n_lines),
        str(n_rows),
        str(n_regs),
        str(loom_p),
        md5(loom_p),
        str(ctx_p),
        md5(ctx_p),
        " ".join(cmd),
    ]) + "\n",
    encoding="utf-8",
)
print("end %s run_info=%s" % (now(), info), flush=True)
