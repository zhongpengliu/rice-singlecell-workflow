"""第 23 步。用第 18 步全部启动子和第 21 步矩阵建立日本晴 MSU7 基因排名库。"""
import argparse
import csv
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pyarrow.feather as feather

DB = Path(__file__).resolve().parents[1]
TOOLS = DB.parent / "tools/database"
BUILDER = TOOLS / "create_cisTarget_databases/create_cistarget_motif_databases.py"
CBUST = TOOLS / "cbust"
FASTA = DB / "promoters/promoters.fa"
MOTIFS = DB / "clusterbuster"
OUTPUT = DB / "cistarget"
PREFIX = "MSU7_TSS_up2000_down500"


def inputs():
    # 先单独通过第 18、21 步复检。这里防止选错文件或遗漏矩阵后启动长任务。
    if OUTPUT.exists() or OUTPUT.is_symlink():
        raise ValueError(f"{OUTPUT} 已存在，停止。已有结果请运行 check_cistarget.py。")
    version = subprocess.run([CBUST, "-V"], check=True, text=True, capture_output=True)
    if not BUILDER.is_file() or "commit: 5911cd6" not in version.stdout + version.stderr:
        raise ValueError("请检查第 04 步建库工具。")
    with FASTA.open() as f:
        genes = sorted(line[1:].rstrip() for line in f if line.startswith(">"))
    if len(genes) != 55986 or len(set(genes)) != len(genes):
        raise ValueError("需要第 18 步的 55,986 条不同基因启动子。")
    names = (MOTIFS / "motifs.txt").read_text().splitlines()
    files = sorted(p.stem for p in (MOTIFS / "motifs").glob("*.cb") if p.is_file() and p.stat().st_size)
    if len(names) != 1331 or names != sorted(set(names)) or names != files:
        raise ValueError("第 21 步的 1,331 个矩阵和清单不一致。")
    return genes, names


def score_summary(folder, genes, names):
    # 直接读每列一个 motif 的分数表。全同分行仍有随机排名，需明确标出。
    scores = feather.read_table(folder / f"{PREFIX}.motifs_vs_genes.scores.feather")
    if scores.column_names != names + ["genes"] or scores["genes"].to_pylist() != genes:
        raise ValueError("建库后的 motif 或基因编号与输入不一致。")
    constant = 0
    with (folder / "motif_scores.tsv").open("x", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["motif_id", "positive_genes", "min_score", "max_score", "score_status"])
        for name in names:
            values = scores[name].to_numpy()
            if not np.isfinite(values).all() or values.min() < 0:
                raise ValueError(f"分数异常 {name}")
            low, high = values.min(), values.max()
            status = "variable" if high > low else "constant"
            constant += int(status == "constant")
            writer.writerow([name, np.count_nonzero(values > 0), str(low), str(high), status])
    return constant


def build(threads):
    if threads < 1:
        raise ValueError("--threads 至少为 1。")
    genes, names = inputs()
    with TemporaryDirectory(dir=DB, prefix=".cistarget-") as tmp:
        folder = Path(tmp) / "cistarget"
        folder.mkdir()
        # '^' 只匹配开头的空串，保留完整基因名。无额外侧翼，种子 42 用于同分排序。
        subprocess.run([
            sys.executable, "-E", "-s", "-B", BUILDER, "--cbust", CBUST,
            "-f", FASTA, "-M", MOTIFS / "motifs", "-m", MOTIFS / "motifs.txt",
            "-o", folder / PREFIX, "-g", "^", "-b", "0", "-s", "42", "-t", str(threads),
        ], check=True)
        for suffix in ("genes_vs_motifs.rankings", "genes_vs_motifs.scores", "motifs_vs_genes.scores"):
            with (folder / f"{PREFIX}.{suffix}.feather").open("rb") as f:
                if f.read(6) != b"ARROW1":
                    raise ValueError(f"需要 Feather v2 格式 {suffix}")
        constant = score_summary(folder, genes, names)
        # 三个库和分数汇总写齐后一起移入，避免半套结果或并发覆盖。
        subprocess.run(["mv", "-nT", folder, OUTPUT], check=True)
        if folder.exists():
            raise ValueError(f"{OUTPUT} 已存在，未覆盖。")
    print(f"请查看 {OUTPUT}/motif_scores.tsv，再单独运行 check_cistarget.py。")
    print(f"PASS  23  完整库 {len(names):,} 个 motif × {len(genes):,} 个基因，全同分 {constant} 个 motif。")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--threads", type=int, default=1, help="同时扫描的进程数，默认 1，不超过分配的 CPU 数")
    args = parser.parse_args()
    try:
        build(args.threads)
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        raise SystemExit(f"FAIL  23  {error}")
