#!/usr/bin/env python3
"""
PlantTFDB v5 整理第 2 步：从 MEME 文件提取 motif 概率矩阵。

意义：
    MEME 文件含 269 条“TF 对应 motif”的记录，但其中只有 259 个不同
    Matrix_id。10 个 Matrix_id 各被两个 TF 共用。本脚本验证共用矩阵的
    数值完全相同，并按 Matrix_id 只保留一份数学矩阵；TF 关系不在此步删除。

输入：
    original/Osj_TF_binding_motifs.meme.gz
    work/01_motif_TF_records.tsv

输出：
    work/02_MEME_inventory.tsv       269 条 MEME 记录的审计表
    work/02_motif_matrices.tsv       259 个唯一矩阵的长表
    work/02_summary.txt              数量检查
"""

import argparse
import csv
import gzip
import math
import re
from collections import Counter, defaultdict
from pathlib import Path


DEFAULT_ROOT = Path(
    "/public/home/liuzhongpeng/rice_singlecell_atlas/"
    "scenic_reproduce/reference/PlantTFDB_v5_rice"
)


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=DEFAULT_ROOT)
    return parser.parse_args()


def read_meme(path):
    """返回 gene、Matrix_id、nsites 和 position × A/C/G/T 概率。"""
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        lines = handle.readlines()

    entries = []
    index = 0
    while index < len(lines):
        if not lines[index].startswith("MOTIF "):
            index += 1
            continue

        fields = lines[index].split()
        if len(fields) != 3:
            raise ValueError(f"无法解析 MOTIF 行：{lines[index].strip()}")
        source_gene, matrix_id = fields[1:]

        index += 1
        while index < len(lines) and "letter-probability matrix:" not in lines[index]:
            index += 1
        if index == len(lines):
            raise ValueError(f"{source_gene} / {matrix_id} 缺少概率矩阵")

        width_match = re.search(r"\bw=\s*(\d+)", lines[index])
        nsites_match = re.search(r"\bnsites=\s*([0-9.eE+-]+)", lines[index])
        if not width_match or not nsites_match:
            raise ValueError(f"无法读取 {matrix_id} 的 w 或 nsites")
        width = int(width_match.group(1))
        nsites = float(nsites_match.group(1))

        matrix = []
        for raw in lines[index + 1:index + 1 + width]:
            values = [float(value) for value in raw.split()]
            if len(values) != 4:
                raise ValueError(f"{matrix_id} 的矩阵不是 A/C/G/T 四列")
            if not all(math.isfinite(value) and value >= 0 for value in values):
                raise ValueError(f"{matrix_id} 含非法概率")
            if not math.isclose(sum(values), 1.0, rel_tol=0, abs_tol=2e-5):
                raise ValueError(f"{matrix_id} 某位置概率和不为 1：{sum(values)}")
            matrix.append(values)

        if len(matrix) != width:
            raise ValueError(f"{matrix_id} 的实际长度与 w 不一致")
        entries.append({
            "source_gene_id": source_gene,
            "matrix_id": matrix_id,
            "nsites": nsites,
            "matrix": matrix,
        })
        index += width + 1

    return entries


args = parse_args()
root = args.root.expanduser().resolve()
original = root / "original"
work = root / "work"

meme_file = original / "Osj_TF_binding_motifs.meme.gz"
relations_file = work / "01_motif_TF_records.tsv"
inventory_out = work / "02_MEME_inventory.tsv"
matrices_out = work / "02_motif_matrices.tsv"
summary_out = work / "02_summary.txt"

for path in (meme_file, relations_file):
    if not path.is_file():
        raise FileNotFoundError(f"找不到输入文件：{path}")

with relations_file.open(newline="", encoding="utf-8-sig") as handle:
    relations = list(csv.DictReader(handle, delimiter="\t"))

entries = read_meme(meme_file)

expected_pairs = {(x["source_gene_id"], x["matrix_id"]) for x in relations}
observed_pairs = {(x["source_gene_id"], x["matrix_id"]) for x in entries}
if expected_pairs != observed_pairs:
    raise ValueError(
        "MEME 与 Step 1 关系不一致："
        f"MEME 缺少 {len(expected_pairs - observed_pairs)}；"
        f"MEME 多出 {len(observed_pairs - expected_pairs)}"
    )


# 同一个 Matrix_id 可注释给多个 TF，但数学矩阵必须一致。
by_matrix = defaultdict(list)
for entry in entries:
    by_matrix[entry["matrix_id"]].append(entry)

unique_matrices = {}
for matrix_id, group in by_matrix.items():
    first = group[0]["matrix"]
    if any(entry["matrix"] != first for entry in group[1:]):
        raise ValueError(f"同一 Matrix_id {matrix_id} 出现不同数学矩阵")
    unique_matrices[matrix_id] = first

with inventory_out.open("w", newline="", encoding="utf-8") as handle:
    fields = [
        "source_gene_id", "matrix_id", "motif_length", "nsites",
        "TF_count_for_matrix", "shared_matrix",
    ]
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    for entry in entries:
        count = len(by_matrix[entry["matrix_id"]])
        writer.writerow({
            "source_gene_id": entry["source_gene_id"],
            "matrix_id": entry["matrix_id"],
            "motif_length": len(entry["matrix"]),
            "nsites": f"{entry['nsites']:g}",
            "TF_count_for_matrix": count,
            "shared_matrix": "yes" if count > 1 else "no",
        })

with matrices_out.open("w", newline="", encoding="utf-8") as handle:
    fields = ["matrix_id", "position", "A", "C", "G", "T"]
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    for matrix_id in sorted(unique_matrices):
        for position, values in enumerate(unique_matrices[matrix_id], start=1):
            writer.writerow({
                "matrix_id": matrix_id,
                "position": position,
                "A": f"{values[0]:.9g}",
                "C": f"{values[1]:.9g}",
                "G": f"{values[2]:.9g}",
                "T": f"{values[3]:.9g}",
            })

shared_ids = sorted(matrix_id for matrix_id, group in by_matrix.items() if len(group) > 1)
summary_lines = [
    f"MEME 中的 TF–motif 记录：{len(entries)}",
    f"不同 Matrix_id：{len(unique_matrices)}",
    f"被多个 TF 共用的 Matrix_id：{len(shared_ids)}",
    f"共用矩阵涉及的 TF–motif 记录：{sum(len(by_matrix[x]) for x in shared_ids)}",
    "共用 Matrix_id 的数学矩阵一致：是",
]
summary_out.write_text("\n".join(summary_lines) + "\n", encoding="utf-8")

print("\n".join(summary_lines))
print(f"MEME 审计表：{inventory_out}")
print(f"唯一矩阵长表：{matrices_out}")
print(f"统计摘要：{summary_out}")

