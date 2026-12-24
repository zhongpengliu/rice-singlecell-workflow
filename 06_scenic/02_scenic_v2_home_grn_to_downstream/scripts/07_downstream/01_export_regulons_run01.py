#!/usr/bin/env python3
"""07-1：从完整 ctx 导出 GMT/TXT。仅在导出时保留至少 10 个靶基因的 regulon。

在 pySCENIC 0.12.1 容器内运行（需要 pyscenic.cli.utils.load_signatures）。
最小靶基因数筛选只写入 GMT/TXT，不回写或替换 AUCell。
"""
import argparse
import hashlib
import shutil
import socket
import sys
import time
from pathlib import Path

import yaml
from pyscenic.cli.utils import load_signatures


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
P = cfg["parameters"]
inp = cfg["inputs"]
out_root = Path(cfg["outputs"]["regulon_export"])
run_tag = P["run_tag"]
outdir = out_root / run_tag
tmp_dir = out_root / (run_tag + ".tmp")
gmt_name = "02_ctx.regulons.gmt"
txt_name = "02_ctx.regulons.txt"
info_name = "run_info.txt"

if outdir.exists():
    sys.exit("输出目录已存在，拒绝覆盖：%s" % outdir)

ctx_p = Path(inp["ctx_regulons"])
if not ctx_p.is_file() or ctx_p.stat().st_size == 0:
    sys.exit("ctx regulon 表不存在或为空：%s" % ctx_p)

with ctx_p.open(encoding="utf-8") as f:
    h1 = f.readline()
    h2 = f.readline()
    h3 = f.readline()
    if "AUC" not in h2 or not h3.startswith("TF\tMotifID"):
        sys.exit("ctx 表头异常")
    n_ctx_rows = sum(1 for line in f if line.strip())
if n_ctx_rows < 1:
    sys.exit("ctx 表没有数据行")

min_regulon_size = int(P["export_min_targets"])
description = P["gmt_description"]
expected_n_regulons = int(P["expected_n_regulons"])

print("start %s host=%s run_tag=%s" % (now(), socket.gethostname(), run_tag), flush=True)
print("ctx_regulons=%s bytes=%d rows=%d" % (ctx_p, ctx_p.stat().st_size, n_ctx_rows), flush=True)
print("export_min_targets=%d description=%s" % (min_regulon_size, description), flush=True)

if tmp_dir.exists():
    print("removing leftover tmp dir %s" % tmp_dir, flush=True)
    shutil.rmtree(tmp_dir)
out_root.mkdir(parents=True, exist_ok=True)
tmp_dir.mkdir(parents=True, exist_ok=False)

t0 = time.time()
regulons = load_signatures(str(ctx_p))
n_loaded = len(regulons)
tfs = sorted(set(x.transcription_factor for x in regulons))
print("load_signatures n_regulons=%d n_TF=%d" % (n_loaded, len(tfs)), flush=True)
if n_loaded != expected_n_regulons or len(tfs) != expected_n_regulons:
    sys.exit("ctx 经 load_signatures 得到 %d 个 regulon、%d 个 TF，期望均为 %d" % (
        n_loaded, len(tfs), expected_n_regulons))

kept = [x for x in regulons if len(x.genes) >= min_regulon_size]
print("GMT/TXT 保留 regulon（len(genes)>=%d）：%d / %d" % (
    min_regulon_size, len(kept), n_loaded), flush=True)
if len(kept) < 1:
    sys.exit("没有满足最小靶基因数的 regulon")

gmt_tmp = tmp_dir / gmt_name
txt_tmp = tmp_dir / txt_name
with gmt_tmp.open("w", encoding="utf-8") as gmt, txt_tmp.open("w", encoding="utf-8") as txt:
    for regulon in kept:
        genes = list(regulon.genes)
        name = "%s(%dg)" % (regulon.transcription_factor, len(genes))
        gmt.write("\t".join([name, description] + list(genes)) + "\n")
        txt.write("%s\t%s\t%s\n" % (name, description, ",".join(genes)))

elapsed = time.time() - t0
if gmt_tmp.stat().st_size == 0 or txt_tmp.stat().st_size == 0:
    sys.exit("GMT 或 TXT 输出为空")

n_gmt_lines = sum(1 for line in gmt_tmp.open(encoding="utf-8") if line.strip())
if n_gmt_lines != len(kept):
    sys.exit("GMT 行数 %d 与保留 regulon 数 %d 不一致" % (n_gmt_lines, len(kept)))

info_tmp = tmp_dir / info_name
info_tmp.write_text(
    "\t".join([
        "run_tag", "export_min_targets", "gmt_description",
        "n_ctx_rows", "n_loaded_regulons", "n_loaded_TF", "n_exported_regulons",
        "host", "elapsed_sec", "gmt_bytes", "txt_bytes",
        "ctx_regulons", "ctx_md5",
    ]) + "\n" + "\t".join([
        run_tag,
        str(min_regulon_size),
        description,
        str(n_ctx_rows),
        str(n_loaded),
        str(len(tfs)),
        str(len(kept)),
        socket.gethostname(),
        "%.1f" % elapsed,
        str(gmt_tmp.stat().st_size),
        str(txt_tmp.stat().st_size),
        str(ctx_p),
        md5(ctx_p),
    ]) + "\n",
    encoding="utf-8",
)

tmp_dir.replace(outdir)
gmt_file = outdir / gmt_name
txt_file = outdir / txt_name
info = outdir / info_name
print("finished elapsed_sec=%.1f kept=%d GMT=%s bytes=%d TXT=%s bytes=%d" % (
    elapsed, len(kept), gmt_file, gmt_file.stat().st_size, txt_file, txt_file.stat().st_size), flush=True)
print("end %s run_info=%s" % (now(), info), flush=True)
