#!/usr/bin/env python3
"""
CIS-BP + PlantTFDB 合并第 4 步：验证最终参考库是否可用于建库和 ctx。

检查内容：
    1. motifs_list、.cb、annotations 和 manifest 的 motif ID 完全一致；
    2. annotations 没有重复 combined motif–TF；
    3. 所有 TF 使用 LOC-Os... MSU7 格式；
    4. 每个 .cb 为四列非负数，逐位置总和约为 1000；
    5. 每条原始来源注释都有 combined motif 映射。
"""

import argparse
import csv
import math
import re
from pathlib import Path


DEFAULT_ROOT = Path(
    "/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/reference/"
    "Combined_CISBP310_PlantTFDBv5_rice"
)
MSU7_PATTERN = re.compile(r"^LOC-Os\d{2}g\d+$")


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-root", type=Path, default=DEFAULT_ROOT)
    return parser.parse_args()


def read_lines(path):
    return {line.strip() for line in path.read_text(encoding="utf-8").splitlines()
            if line.strip()}


args = parse_args()
root = args.out_root.expanduser().resolve()
final = root / "final"

required = [
    final / "motifs_list.txt",
    final / "motif_supported_TF_list.txt",
    final / "all_candidate_TF_list.txt",
    final / "motif_annotations.tbl",
    final / "motif_source_manifest.tsv",
    final / "source_motif_to_combined_motif.tsv",
    final / "source_motif_TF_relationships.tsv",
]
for path in required:
    if not path.is_file():
        raise FileNotFoundError(path)

motifs = read_lines(final / "motifs_list.txt")
cb_paths = {path.stem: path for path in (final / "motifs_cb_format").glob("*.cb")}

with (final / "motif_annotations.tbl").open(newline="", encoding="utf-8-sig") as handle:
    annotations = list(csv.DictReader(handle, delimiter="\t"))
with (final / "motif_source_manifest.tsv").open(newline="", encoding="utf-8-sig") as handle:
    manifest = list(csv.DictReader(handle, delimiter="\t"))
with (final / "source_motif_to_combined_motif.tsv").open(newline="", encoding="utf-8-sig") as handle:
    equivalence = list(csv.DictReader(handle, delimiter="\t"))
with (final / "source_motif_TF_relationships.tsv").open(newline="", encoding="utf-8-sig") as handle:
    source_relations = list(csv.DictReader(handle, delimiter="\t"))

annotation_motifs = {row["#motif_id"] for row in annotations}
manifest_motifs = {row["motif_id"] for row in manifest}
if not (motifs == set(cb_paths) == annotation_motifs == manifest_motifs):
    raise RuntimeError("motifs_list、.cb、annotations 或 manifest 的 motif ID 不一致")

pairs = [(row["#motif_id"], row["gene_name"]) for row in annotations]
if len(pairs) != len(set(pairs)):
    raise RuntimeError("annotations 存在重复 combined motif–TF 组合")

invalid_tfs = sorted({row["gene_name"] for row in annotations
                      if not MSU7_PATTERN.fullmatch(row["gene_name"])})
if invalid_tfs:
    raise RuntimeError(f"annotations 存在非 MSU7 TF：{invalid_tfs[:10]}")

for motif_id, path in cb_paths.items():
    lines = path.read_text(encoding="utf-8-sig").splitlines()
    if not lines or lines[0].strip() != f">{motif_id}":
        raise RuntimeError(f".cb 表头错误：{path}")
    if len(lines) == 1:
        raise RuntimeError(f".cb 没有矩阵：{path}")
    for line_number, text in enumerate(lines[1:], start=2):
        values = [float(value) for value in text.split()]
        if len(values) != 4 or not all(math.isfinite(x) and x >= 0 for x in values):
            raise RuntimeError(f".cb 数值错误：{path}:{line_number}")
        if not math.isclose(sum(values), 1000.0, rel_tol=0, abs_tol=0.002):
            raise RuntimeError(f".cb 行总和不为 1000：{path}:{line_number}")

mapping_keys = {
    (row["source_key"], row["source_motif_id"]): row["combined_motif_id"]
    for row in equivalence
}
for row in source_relations:
    key = (row["source_key"], row["source_motif_id"])
    if mapping_keys.get(key) != row["combined_motif_id"]:
        raise RuntimeError(f"来源关系没有正确映射：{key}")

motif_tfs = read_lines(final / "motif_supported_TF_list.txt")
annotation_tfs = {row["gene_name"] for row in annotations}
if motif_tfs != annotation_tfs:
    raise RuntimeError("motif_supported_TF_list 与 annotations 不一致")

candidate_tfs = read_lines(final / "all_candidate_TF_list.txt")
if not annotation_tfs.issubset(candidate_tfs):
    raise RuntimeError("候选 TF 列表没有覆盖全部 motif 支持 TF")

cross_database_groups = sum(
    len(row["source_databases"].split(";")) > 1 for row in manifest
)
report = [
    "验证结果：通过",
    f"最终 motif：{len(motifs)}",
    f"最终 .cb：{len(cb_paths)}",
    f"最终 motif–TF：{len(annotations)}",
    f"最终 motif 支持 TF：{len(annotation_tfs)}",
    f"最终候选 TF：{len(candidate_tfs)}",
    f"跨数据库等价 motif 组：{cross_database_groups}",
    f"被追踪的来源 motif：{len(equivalence)}",
    f"被追踪的来源 motif–TF：{len(source_relations)}",
    "所有 .cb 行总和约为 1000：是",
    "所有 TF 均为 LOC-Os...：是",
    "同一 motif 对多个不同 TF：允许并保留",
]

report_file = final / "validation_report.txt"
report_file.write_text("\n".join(report) + "\n", encoding="utf-8")
print("\n".join(report))
print(f"验证报告：{report_file}")

