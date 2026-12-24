#!/usr/bin/env python3
"""07-2：用 load_signatures 把完整 ctx 收成 TF 级汇总表和 TF–target 长表。

在 pySCENIC 0.12.1 容器内运行。不设最小靶基因数，不依赖 AUCell。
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
out_root = Path(cfg["outputs"]["summary"])
run_tag = P["run_tag"]
outdir = out_root / run_tag
tmp_dir = out_root / (run_tag + ".tmp")
summary_name = "04_regulon_summary.tsv"
pair_name = "04_regulon_TF_target_pairs.tsv"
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

expected_n_regulons = int(P["expected_n_regulons"])

print("start %s host=%s run_tag=%s" % (now(), socket.gethostname(), run_tag), flush=True)
print("ctx_regulons=%s bytes=%d rows=%d" % (ctx_p, ctx_p.stat().st_size, n_ctx_rows), flush=True)
print("summary uses full ctx; no min-target filter", flush=True)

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

summary_tmp = tmp_dir / summary_name
pair_tmp = tmp_dir / pair_name
n_pairs = 0
n_targets = []
with summary_tmp.open("w", encoding="utf-8") as summary, pair_tmp.open("w", encoding="utf-8") as pairs:
    summary.write("regulon\tTF\tn_targets\ttarget_genes\n")
    pairs.write("regulon\tTF\ttarget_gene\n")
    for regulon in sorted(regulons, key=lambda x: x.transcription_factor):
        tf = regulon.transcription_factor
        genes = sorted(regulon.genes)
        n_targets.append(len(genes))
        summary.write("%s\t%s\t%d\t%s\n" % (regulon.name, tf, len(genes), ",".join(genes)))
        for gene in genes:
            pairs.write("%s\t%s\t%s\n" % (regulon.name, tf, gene))
            n_pairs += 1

elapsed = time.time() - t0
if summary_tmp.stat().st_size == 0 or pair_tmp.stat().st_size == 0:
    sys.exit("汇总表或 TF–target 长表为空")

n_summary_rows = sum(1 for line in summary_tmp.open(encoding="utf-8") if line.strip()) - 1
n_pair_rows = sum(1 for line in pair_tmp.open(encoding="utf-8") if line.strip()) - 1
if n_summary_rows != n_loaded:
    sys.exit("汇总表行数 %d 与 regulon 数 %d 不一致" % (n_summary_rows, n_loaded))
if n_pair_rows != n_pairs:
    sys.exit("TF–target 行数 %d 与计数 %d 不一致" % (n_pair_rows, n_pairs))

info_tmp = tmp_dir / info_name
info_tmp.write_text(
    "\t".join([
        "run_tag", "n_ctx_rows", "n_regulons", "n_TF", "n_pairs",
        "min_n_targets", "max_n_targets",
        "host", "elapsed_sec", "summary_bytes", "pairs_bytes",
        "ctx_regulons", "ctx_md5",
    ]) + "\n" + "\t".join([
        run_tag,
        str(n_ctx_rows),
        str(n_loaded),
        str(len(tfs)),
        str(n_pairs),
        str(min(n_targets)),
        str(max(n_targets)),
        socket.gethostname(),
        "%.1f" % elapsed,
        str(summary_tmp.stat().st_size),
        str(pair_tmp.stat().st_size),
        str(ctx_p),
        md5(ctx_p),
    ]) + "\n",
    encoding="utf-8",
)

tmp_dir.replace(outdir)
summary_file = outdir / summary_name
pair_file = outdir / pair_name
info = outdir / info_name
print("regulon 数量：%d" % n_loaded, flush=True)
print("TF–target 关系数：%d" % n_pairs, flush=True)
print("n_targets range：%d–%d" % (min(n_targets), max(n_targets)), flush=True)
print("finished elapsed_sec=%.1f summary=%s pairs=%s" % (
    elapsed, summary_file, pair_file), flush=True)
print("end %s run_info=%s" % (now(), info), flush=True)
