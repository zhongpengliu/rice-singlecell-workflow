"""第 23 步可选诊断。独立复扫指定的一个 motif，与完整分数库逐基因比较。"""
import argparse
import csv
import random
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pyarrow.feather as feather
from Bio import SeqIO

DB = Path(__file__).resolve().parents[1]
CBUST = DB.parent / "tools/database/cbust"
FASTA = DB / "promoters/promoters.fa"
SCORES = DB / "cistarget/MSU7_TSS_up2000_down500.motifs_vs_genes.scores.feather"


def scan(matrix, fasta, lengths):
    # 与建库参数相同。额外用 -v 逐条核对扫描记录，区分无命中和未运行。
    run = subprocess.run([CBUST, "-v", "-f", "4", "-c", "0.0", "-r", "10000", "-b", "0",
                          "-t", "1", matrix, fasta], text=True, capture_output=True, check=True)
    if run.stderr.strip().splitlines() != [f"Scanning {g} ({n} bp)..." for g, n in lengths.items()]:
        raise ValueError("扫描记录和输入序列不符。")
    if not run.stdout:
        return {}
    header, *lines = run.stdout.splitlines()
    if header != "# Sequence name\tScore" or not lines:
        raise ValueError("cbust 输出表头或得分记录异常。")
    hits = {}
    for line in lines:
        gene, score = line.split("\t")
        if gene not in lengths or gene in hits or not np.isfinite(float(score)) or float(score) < 0:
            raise ValueError(f"异常得分记录 {line}")
        hits[gene] = np.float32(score)
    return hits


def diagnose(matrix):
    # 仅在无报告时做模拟对照。每个位点选一个最高权重碱基，并列时按 A/C/G/T 取第一个。
    pwm = np.loadtxt(matrix, skiprows=1)
    word = "".join("ACGT"[j] for j in pwm.argmax(axis=1))
    reverse = word.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    background = "".join(random.Random(42).choices("ACGT", k=2501))
    tests = {"background": background}
    for label, pattern in [("forward", word), ("reverse", reverse)]:
        tests[label] = background[:1200] + pattern + background[1200 + len(word):]
    with TemporaryDirectory() as tmp:
        example = Path(tmp) / "controls.fa"
        example.write_text("".join(f">{k}\n{v}\n" for k, v in tests.items()))
        hits = scan(matrix, example, {k: len(v) for k, v in tests.items()})
    for label in tests:
        print(f"模拟 {label}  {hits.get(label, '未报告')!s}")
    if not all(hits.get(label, 0) > 0 for label in ("forward", "reverse")):
        raise ValueError("模拟匹配未得到正分，需另查矩阵和参数。")

    # 最少错配数只帮助解释。忽略含 N 的窗口，不用这个数替代软件评分。
    best, total = len(word), 0
    for entry in SeqIO.parse(FASTA, "fasta"):
        seq = np.frombuffer(bytes(entry.seq), dtype=np.uint8)
        if len(seq) < len(word):
            continue
        windows = np.lib.stride_tricks.sliding_window_view(seq, len(word))
        valid = ~np.any(windows == ord("N"), axis=1)
        total += int(valid.sum())
        if valid.any():
            for pattern in (word, reverse):
                diff = np.count_nonzero(windows != np.frombuffer(pattern.encode(), dtype=np.uint8), axis=1)
                best = min(best, int(diff[valid].min()))
    print(f"窗口长度 {len(word)} bp，不含 N 的窗口 {total:,} 个，双链最少错配 {best} 位。")


def check(name):
    if name not in (DB / "clusterbuster/motifs.txt").read_text().splitlines():
        raise ValueError("请给出第 21 步清单中的单个 motif 编号，不加 .cb。")
    matrix = DB / "clusterbuster/motifs" / f"{name}.cb"
    with (DB / "promoters/promoters.tsv").open() as f:
        lengths = {r["gene_id"]: int(r["length_bp"]) for r in csv.DictReader(f, delimiter="\t")}
    scores = feather.read_table(SCORES, columns=["genes", name])
    genes = scores["genes"].to_pylist()
    if len(lengths) != 55986 or genes != sorted(lengths):
        raise ValueError("分数库和启动子基因清单不符。")
    hits = scan(matrix, FASTA, lengths)
    if not np.array_equal(scores[name].to_numpy(), [hits.get(g, 0) for g in genes]):
        raise ValueError(f"{name} 的复扫分数和完整库不一致。")
    if not hits:
        diagnose(matrix)
    print(f"PASS  23  {name} 复扫 {len(genes):,} 条启动子，报告 {len(hits):,} 个基因，分数全部一致。")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("motif_id", help="例如 CISBP_M08183_3_10")
    args = parser.parse_args()
    try:
        check(args.motif_id)
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as error:
        raise SystemExit(f"FAIL  23  {error}")
