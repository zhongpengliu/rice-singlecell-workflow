#!/usr/bin/env python3
"""从 PlantTFDB 日本晴水稻 TF 表生成每行一个基因的 pySCENIC TF 名单。"""

import argparse
import csv
import gzip
from pathlib import Path


def prepare(reference_dir):
    source = reference_dir / "Osj_TF_list.txt.gz"
    output = reference_dir / "Rice_plantTFDB_TF_list.txt"
    if not source.is_file():
        raise FileNotFoundError(f"缺少 PlantTFDB 原始表：{source}")
    if output.exists():
        raise FileExistsError(f"TF 名单已存在，请先检查而不要覆盖：{output}")

    with gzip.open(source, "rt", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows or not {"TF_ID", "Gene_ID", "Family"}.issubset(rows[0]):
        raise ValueError("PlantTFDB TF 表缺少 TF_ID、Gene_ID 或 Family 列")

    # 一条 Gene_ID 可以对应多个转录本；pySCENIC 使用基因 ID。
    genes = {row["Gene_ID"].replace("LOC_Os", "LOC-Os", 1)
             for row in rows if row["Gene_ID"]}
    if not genes:
        raise ValueError("TF 表中没有 Gene_ID")
    output.write_text("\n".join(sorted(genes)) + "\n", encoding="utf-8")
    print(f"原始 TF 记录 {len(rows)} 条；去重后 {len(genes)} 个基因：{output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-dir", type=Path, required=True,
                        help="含 Osj_TF_list.txt.gz 的目录；输出写入同一目录")
    arguments = parser.parse_args()
    prepare(arguments.reference_dir)
