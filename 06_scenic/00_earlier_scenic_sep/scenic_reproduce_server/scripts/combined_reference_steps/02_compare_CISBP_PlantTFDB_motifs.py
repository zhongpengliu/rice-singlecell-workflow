#!/usr/bin/env python3
"""
CIS-BP + PlantTFDB 合并第 2 步：比较 motif 数学矩阵并建立等价关系。

意义：
    一个 motif 可对应多个 TF，这些关系不会合并。本步只识别 A/C/G/T
    数学矩阵完全相同的 motif；反向互补矩阵也视为同一个 DNA 识别模型。
    每组等价矩阵获得一个稳定的 RiceCombined_<hash> ID。

输入：
    work/01_source_motif_inventory.tsv

输出：
    work/02_motif_equivalence.tsv
    work/02_combined_matrices.tsv
    work/02_equivalent_groups.tsv
    work/02_summary.txt
"""

import argparse
import csv
import hashlib
import math
from collections import defaultdict
from pathlib import Path


DEFAULT_ROOT = Path(
    "/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/reference/"
    "Combined_CISBP310_PlantTFDBv5_rice"
)
ROUND_DIGITS = 8
OUTPUT_SCALE = 1000.0


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-root", type=Path, default=DEFAULT_ROOT)
    return parser.parse_args()


def read_cb(path):
    matrix = []
    lines = path.read_text(encoding="utf-8-sig").splitlines()
    if not lines or not lines[0].startswith(">"):
        raise ValueError(f".cb 缺少 >motif 表头：{path}")
    for line_number, text in enumerate(lines[1:], start=2):
        if not text.strip():
            continue
        try:
            values = [float(value) for value in text.split()]
        except ValueError as error:
            raise ValueError(f"{path}:{line_number} 不是数值") from error
        if len(values) != 4:
            raise ValueError(f"{path}:{line_number} 不是 A/C/G/T 四列")
        if not all(math.isfinite(value) and value >= 0 for value in values):
            raise ValueError(f"{path}:{line_number} 含非法数值")
        total = sum(values)
        if total <= 0:
            raise ValueError(f"{path}:{line_number} 行总和为 0")
        matrix.append(tuple(round(value / total, ROUND_DIGITS) for value in values))
    if not matrix:
        raise ValueError(f".cb 没有矩阵位置：{path}")
    return tuple(matrix)


def reverse_complement(matrix):
    """反转位置，并将 A/C/G/T 变为 T/G/C/A。"""
    return tuple((row[3], row[2], row[1], row[0]) for row in reversed(matrix))


def serialize(matrix):
    return "|".join(",".join(f"{value:.{ROUND_DIGITS}f}" for value in row)
                    for row in matrix)


args = parse_args()
out_root = args.out_root.expanduser().resolve()
work = out_root / "work"
inventory_file = work / "01_source_motif_inventory.tsv"

if not inventory_file.is_file():
    raise FileNotFoundError(f"请先运行 Step 01：{inventory_file}")

with inventory_file.open(newline="", encoding="utf-8-sig") as handle:
    inventory = list(csv.DictReader(handle, delimiter="\t"))

groups = defaultdict(list)
canonical_matrices = {}

for row in inventory:
    matrix = read_cb(Path(row["cb_file"]))
    reverse = reverse_complement(matrix)
    forward_text = serialize(matrix)
    reverse_text = serialize(reverse)
    if forward_text <= reverse_text:
        canonical = matrix
        orientation = "forward"
        fingerprint_text = forward_text
    else:
        canonical = reverse
        orientation = "reverse_complement"
        fingerprint_text = reverse_text

    fingerprint = hashlib.sha256(fingerprint_text.encode()).hexdigest()
    combined_id = f"RiceCombined_{fingerprint[:16]}"
    groups[combined_id].append({**row, "orientation": orientation,
                                "fingerprint": fingerprint})
    canonical_matrices[combined_id] = canonical

# 16 位 hash 出现碰撞时立即停止，不能错误合并。
for combined_id, rows in groups.items():
    fingerprints = {row["fingerprint"] for row in rows}
    if len(fingerprints) != 1:
        raise RuntimeError(f"combined ID hash 碰撞：{combined_id}")

equivalence_rows = []
for combined_id in sorted(groups):
    for row in sorted(groups[combined_id], key=lambda x: (x["source_key"], x["source_motif_id"])):
        equivalence_rows.append({
            "combined_motif_id": combined_id,
            "matrix_fingerprint": row["fingerprint"],
            "source_key": row["source_key"],
            "source_motif_id": row["source_motif_id"],
            "orientation_to_canonical": row["orientation"],
            "cb_file": row["cb_file"],
            "TF_count": row["TF_count"],
        })

equivalence_out = work / "02_motif_equivalence.tsv"
with equivalence_out.open("w", newline="", encoding="utf-8") as handle:
    fields = list(equivalence_rows[0])
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(equivalence_rows)

matrix_out = work / "02_combined_matrices.tsv"
with matrix_out.open("w", newline="", encoding="utf-8") as handle:
    fields = ["combined_motif_id", "position", "A", "C", "G", "T"]
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    for combined_id in sorted(canonical_matrices):
        for position, row in enumerate(canonical_matrices[combined_id], start=1):
            values = [value / sum(row) * OUTPUT_SCALE for value in row]
            writer.writerow({
                "combined_motif_id": combined_id,
                "position": position,
                "A": f"{values[0]:.6f}",
                "C": f"{values[1]:.6f}",
                "G": f"{values[2]:.6f}",
                "T": f"{values[3]:.6f}",
            })

group_rows = []
cross_database_groups = 0
for combined_id, rows in sorted(groups.items()):
    sources = sorted({row["source_key"] for row in rows})
    if len(sources) > 1:
        cross_database_groups += 1
    group_rows.append({
        "combined_motif_id": combined_id,
        "source_motif_count": len(rows),
        "source_databases": ";".join(sources),
        "source_motif_ids": ";".join(sorted(row["source_motif_id"] for row in rows)),
        "cross_database_equivalent": "yes" if len(sources) > 1 else "no",
    })

groups_out = work / "02_equivalent_groups.tsv"
with groups_out.open("w", newline="", encoding="utf-8") as handle:
    fields = list(group_rows[0])
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(group_rows)

summary = [
    f"输入 motif 文件：{len(inventory)}",
    f"合并后唯一数学矩阵：{len(groups)}",
    f"减少的重复矩阵文件：{len(inventory) - len(groups)}",
    f"同时出现在 CIS-BP 和 PlantTFDB 的等价矩阵组：{cross_database_groups}",
    "反向互补矩阵作为同一 DNA 识别模型：是",
    "motif–TF 关系在本步未删除：是",
]
(work / "02_summary.txt").write_text("\n".join(summary) + "\n", encoding="utf-8")

print("\n".join(summary))
print(f"motif 对照表：{equivalence_out}")
print(f"统一矩阵：{matrix_out}")
print(f"等价组：{groups_out}")
print(f"统计摘要：{work / '02_summary.txt'}")

