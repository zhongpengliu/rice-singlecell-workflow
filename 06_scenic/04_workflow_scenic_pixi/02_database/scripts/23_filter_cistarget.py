"""第 23 步。独立生成去掉全同分 motif 的排名库和两张配套注释表，不重跑扫描。"""
import argparse
import csv
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import pyarrow.compute as pc
import pyarrow.feather as feather

DB = Path(__file__).resolve().parents[1]
FULL = DB / "cistarget"
OUTPUT = DB / "cistarget_filtered"
PREFIX = "MSU7_TSS_up2000_down500"


def select_motifs():
    # 每列一个 motif。只排除所有基因得分完全相同的列，不设置最低命中数。
    scores = feather.read_table(FULL / f"{PREFIX}.motifs_vs_genes.scores.feather")
    names = (DB / "clusterbuster/motifs.txt").read_text().splitlines()
    if len(names) != 1331 or scores.column_names != names + ["genes"] or scores.num_rows != 55986:
        raise ValueError("请先复检第 23 步完整库。")
    excluded = []
    for name in names:
        column = scores[name]
        if column.null_count or not pc.all(pc.is_finite(column)).as_py():
            raise ValueError(f"缺失或非有限分数 {name}")
        bounds = pc.min_max(column).as_py()
        low, high = bounds["min"], bounds["max"]
        if low < 0:
            raise ValueError(f"分数异常 {name}")
        if low == high:
            reason = "all_zero" if high == 0 else "constant_nonzero"
            excluded.append([name, reason])
    if len(excluded) == len(names):
        raise ValueError("全部 motif 均无分数差异，请检查完整库。")
    return names, excluded


def write_annotations(folder, keep):
    # 只按保留下来的 motif 选行。第 22 步原表、证据等级及 TF 编号均不改动。
    for name in ("motif_annotations.tbl", "motif_annotations_experimental.tbl"):
        with (DB / "motif_annotations" / name).open() as src, (folder / name).open("x") as dst:
            header = src.readline()
            if not header.startswith("#motif_id\tgene_name\t"):
                raise ValueError(f"请复检第 22 步 {name}")
            dst.write(header)
            for line in src:
                if line.split("\t", 1)[0] in keep:
                    dst.write(line)


def main():
    if OUTPUT.exists() or OUTPUT.is_symlink():
        raise ValueError(f"{OUTPUT} 已存在，停止。请运行 check_cistarget.py --filtered。")
    names, excluded = select_motifs()
    keep = set(names) - {name for name, reason in excluded}
    ranks = feather.read_table(FULL / f"{PREFIX}.genes_vs_motifs.rankings.feather")
    if ranks["motifs"].to_pylist() != names or ranks.num_columns != 55987:
        raise ValueError("排名库和分数库的编号或维度不一致。")
    # 沿用完整库每一行的原始排名，避免重新打破并列。
    ranks = ranks.filter([name in keep for name in names])
    with TemporaryDirectory(dir=DB, prefix=".cistarget-filtered-") as tmp:
        folder = Path(tmp) / "cistarget_filtered"
        folder.mkdir()
        feather.write_feather(ranks, folder / f"{PREFIX}.variable.genes_vs_motifs.rankings.feather",
                              version=2, compression="zstd")
        with (folder / "excluded_motifs.tsv").open("x", newline="") as f:
            table = csv.writer(f, delimiter="\t", lineterminator="\n")
            table.writerow(["motif_id", "reason"])
            table.writerows(excluded)
        write_annotations(folder, keep)
        subprocess.run(["mv", "-nT", folder, OUTPUT], check=True)
        if folder.exists():
            raise ValueError(f"{OUTPUT} 已存在，未覆盖。")
    print(f"请查看 {OUTPUT}/excluded_motifs.tsv，再单独运行 check_cistarget.py --filtered。")
    print(f"PASS  23  去掉 {len(excluded)} 个全同分 motif，保留 {len(keep):,} 个 motif 和 55,986 个基因。")


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    try:
        main()
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as error:
        raise SystemExit(f"FAIL  23  {error}")
