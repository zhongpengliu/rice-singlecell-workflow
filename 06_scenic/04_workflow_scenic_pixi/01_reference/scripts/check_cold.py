"""第 14 步只读复检。逐行核对作者原表和 20 个日本晴冷响应 TF 的独立峰表。"""
import argparse
import csv
import gzip
import re
from collections import Counter
from contextlib import ExitStack

from reference_common import GENOME, GEO_ERRORS, RAW, TABLES, require

SERIES = RAW / "rice_cold_regulome"
ORIGINAL = "03.cold_regulome_DAP-seq_peaks.bed.gz"
# 论文表 1 中这三个 TF 引自既有研究。保留其原始行，不输出单独文件。
REUSED = {"bZIP39": "ref_27", "DREB1C": "ref_28", "NIGT2": "ref_26"}


def read_table():
    with (TABLES / "14_rice_cold_regulome.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    require(len(rows) == len({r["tf_symbol"] for r in rows}) == len({r["gene_id"] for r in rows}) == 23,
            "需要表 1 中 23 个不同的 TF 及基因编号。")
    counts, selected = {}, {}
    for row in rows:
        tf, gene = row["tf_symbol"], row["gene_id"]
        require(re.fullmatch(r"LOC_Os\d{2}g\d{5}", gene) and re.fullmatch(r"[A-Za-z0-9]+", tf)
                and row["tf_family"], f"请核对 {tf} 的名称、基因编号和家族。")
        counts[tf] = int(row["peak_rows"])
        require(counts[tf] > 0, f"{tf} 的记录数异常。")
        if tf in REUSED:
            require(row["paper_source"] == REUSED[tf] and row["dna_cultivar"] == row["peak_file"] == ".",
                    f"{tf} 是文献复用数据，不应列入本研究的 20 个 TF。")
        else:
            require(row["paper_source"] == "this_study" and row["dna_cultivar"] == "Nipponbare"
                    and row["peak_file"] == f"{gene}_{tf}.bed.gz", f"{tf} 的来源、品种或文件名不符。")
            selected[tf] = row["peak_file"]
    require(len(selected) == 20 and sum(counts.values()) == 345906
            and sum(counts[tf] for tf in selected) == 312662, "请核对新测与复用两组的数量。")
    return counts, selected


def peaks(path, counts):
    # 本表为无表头的七列文本，第 6 列是 TF 名称。按原始字节交给拆分和复检使用。
    require(path.is_file() and not path.is_symlink() and path.stat().st_size == 7010003,
            f"请检查 {path}，本版原件应为 7,010,003 字节。")
    observed = Counter()
    with gzip.open(path, "rb") as handle:
        for n, line in enumerate(handle, 1):
            fields = line.rstrip(b"\n").split(b"\t")
            require(len(fields) == 7 and fields[6], f"原表第 {n} 行列数或末列异常。")
            chrom, tf = fields[0].decode(), fields[5].decode()
            require(tf in counts, f"原表第 {n} 行有清单以外的 TF {tf}。")
            require(0 <= int(fields[1]) < int(fields[2]) <= GENOME.get(chrom, 0),
                    f"原表第 {n} 行超出 MSU7 序列范围。")
            observed[tf] += 1
            yield tf, line
    require(observed == counts, "各 TF 的峰记录数与清单不一致。")


def check(folder, counts, selected):
    source, subset = folder / "original", folder / "this_study"
    for directory, names in [(folder, {"original", "this_study"}), (source, {ORIGINAL}),
                             (subset, set(selected.values()))]:
        require(directory.is_dir() and not directory.is_symlink()
                and {p.name for p in directory.iterdir()} == names, f"请检查目录及文件清单 {directory}")

    # 每读到一行新测数据，就比对对应 TF 文件的下一行。保留重复行、原顺序和全部七列。
    with ExitStack() as stack:
        files = {}
        for tf, name in selected.items():
            path = subset / name
            require(path.is_file() and not path.is_symlink(), f"请核对 {path}")
            files[tf] = stack.enter_context(gzip.open(path, "rb"))
        for tf, line in peaks(source / ORIGINAL, counts):
            if tf in files:
                require(files[tf].readline() == line, f"{tf} 峰表与原件不一致。")
        for tf, handle in files.items():
            require(handle.read(1) == b"", f"{tf} 峰表存在多余记录。")
            print(f"{tf}  {counts[tf]:,} 条峰记录")
    print("original    23 个 TF，345,906 条记录，其中 33,244 条来自 3 个复用 TF。")
    print("this_study  20 个日本晴冷响应 TF，312,662 条记录。")


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    try:
        counts, selected = read_table()
        check(SERIES, counts, selected)
        print("PASS  rice_cold_regulome  原件和 20 份新测 TF 峰表逐行一致。")
    except GEO_ERRORS as error:
        raise SystemExit(f"FAIL  rice_cold_regulome  {error}")
