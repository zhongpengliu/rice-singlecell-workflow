#!/usr/bin/env python3
"""验证合并参考的矩阵、注释、列表和来源一致性。

输入（config.yaml）：outputs.combined_final。
输出（config.yaml）：outputs.combined_validation；查看 validation_report.txt。
当前步骤独立运行，完成后停止。
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config_utils import load_config, new_output_dir

cfg = load_config()
step_out = new_output_dir(cfg["outputs"]["combined_validation"])

import csv
import math
import re

MSU7_PATTERN = re.compile(r"^LOC-Os\d{2}g\d+$")


def read_lines(path):
    return {
        line.strip()
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    }


final = Path(cfg["outputs"]["combined_final"])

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
with (final / "motif_source_manifest.tsv").open(
    newline="", encoding="utf-8-sig"
) as handle:
    manifest = list(csv.DictReader(handle, delimiter="\t"))
with (final / "source_motif_to_combined_motif.tsv").open(
    newline="", encoding="utf-8-sig"
) as handle:
    equivalence = list(csv.DictReader(handle, delimiter="\t"))
with (final / "source_motif_TF_relationships.tsv").open(
    newline="", encoding="utf-8-sig"
) as handle:
    source_relations = list(csv.DictReader(handle, delimiter="\t"))

annotation_motifs = {row["#motif_id"] for row in annotations}
manifest_motifs = {row["motif_id"] for row in manifest}
if not (motifs == set(cb_paths) == manifest_motifs and annotation_motifs <= motifs):
    raise RuntimeError("motifs_list、.cb、annotations 或 manifest 的 motif ID 不一致")

if any("all_ambiguous_candidates" in r["description"] for r in annotations):
    raise RuntimeError("Ambiguous primary relation")
if any(
    r["orthologous_identity"] != "1" or r["motif_similarity_qvalue"] != "0"
    for r in annotations
):
    raise RuntimeError("Neutral compatibility policy violated")
pairs = [(row["#motif_id"], row["gene_name"]) for row in annotations]
if len(pairs) != len(set(pairs)):
    raise RuntimeError("annotations 存在重复 combined motif–TF 组合")

invalid_tfs = sorted(
    {
        row["gene_name"]
        for row in annotations
        if not MSU7_PATTERN.fullmatch(row["gene_name"])
    }
)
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

report_file = step_out / "validation_report.txt"
report_file.write_text("\n".join(report) + "\n", encoding="utf-8")
print("\n".join(report))
print(f"验证报告：{report_file}")
