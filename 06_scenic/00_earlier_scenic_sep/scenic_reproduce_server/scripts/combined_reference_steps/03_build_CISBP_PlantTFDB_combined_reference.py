#!/usr/bin/env python3
"""
CIS-BP + PlantTFDB 合并第 3 步：生成统一的 cisTarget/pySCENIC 参考输入。

意义：
    根据 Step 2 的等价矩阵对照生成一套 .cb，并把两个数据库的注释重新
    指向统一 motif ID。同一 motif 对不同 TF 的关系全部保留；同一
    combined motif–TF 若被两个数据库共同支持，则合并来源说明而不是重复两行。

输入：
    work/01_source_annotations.tsv
    work/02_motif_equivalence.tsv
    work/02_combined_matrices.tsv
    两个来源 final/ 中的 TF 列表

输出：
    final/ 标准 pySCENIC/cisTarget 输入和审计表
"""

import argparse
import csv
import shutil
from collections import defaultdict
from pathlib import Path


REFERENCE_ROOT = Path(
    "/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/reference"
)
DEFAULT_ROOT = REFERENCE_ROOT / "Combined_CISBP310_PlantTFDBv5_rice"


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-root", type=Path, default=DEFAULT_ROOT)
    parser.add_argument(
        "--cisbp-final", type=Path,
        default=REFERENCE_ROOT / "CISBP_3.10_rice/final",
    )
    parser.add_argument(
        "--plant-final", type=Path,
        default=REFERENCE_ROOT / "PlantTFDB_v5_rice/final",
    )
    return parser.parse_args()


def join_unique(rows, field, separator=";"):
    return separator.join(sorted({row[field] for row in rows if row.get(field)}))


def numeric_min(rows, field, default="0"):
    values = []
    for row in rows:
        try:
            values.append(float(row[field]))
        except (KeyError, ValueError):
            pass
    return f"{min(values):g}" if values else default


def numeric_max(rows, field, default="0"):
    values = []
    for row in rows:
        try:
            values.append(float(row[field]))
        except (KeyError, ValueError):
            pass
    return f"{max(values):g}" if values else default


def read_lines_if_exists(path):
    if not path.is_file():
        return set()
    return {line.strip() for line in path.read_text(encoding="utf-8").splitlines()
            if line.strip()}


args = parse_args()
out_root = args.out_root.expanduser().resolve()
cisbp_final = args.cisbp_final.expanduser().resolve()
plant_final = args.plant_final.expanduser().resolve()
work = out_root / "work"
final = out_root / "final"
cb_dir = final / "motifs_cb_format"
cb_dir.mkdir(parents=True, exist_ok=True)
for path in cb_dir.glob("*.cb"):
    path.unlink()

annotations_file = work / "01_source_annotations.tsv"
equivalence_file = work / "02_motif_equivalence.tsv"
matrices_file = work / "02_combined_matrices.tsv"
for path in (annotations_file, equivalence_file, matrices_file):
    if not path.is_file():
        raise FileNotFoundError(f"缺少前一步结果：{path}")

with equivalence_file.open(newline="", encoding="utf-8-sig") as handle:
    equivalence = list(csv.DictReader(handle, delimiter="\t"))
source_to_combined = {
    (row["source_key"], row["source_motif_id"]): row["combined_motif_id"]
    for row in equivalence
}

with annotations_file.open(newline="", encoding="utf-8-sig") as handle:
    source_annotations = list(csv.DictReader(handle, delimiter="\t"))

with matrices_file.open(newline="", encoding="utf-8-sig") as handle:
    matrix_rows = list(csv.DictReader(handle, delimiter="\t"))


# ============================================================
# 1. 写出合并后的 .cb 文件
# ============================================================

matrices = defaultdict(list)
for row in matrix_rows:
    matrices[row["combined_motif_id"]].append(row)

for motif_id, rows in matrices.items():
    rows.sort(key=lambda row: int(row["position"]))
    with (cb_dir / f"{motif_id}.cb").open("w", encoding="utf-8") as handle:
        handle.write(f">{motif_id}\n")
        for row in rows:
            handle.write("\t".join(row[base] for base in "ACGT") + "\n")


# ============================================================
# 2. 将来源注释映射到 combined motif ID
# ============================================================

mapped_source_rows = []
for row in source_annotations:
    key = (row["source_key"], row["source_motif_id"])
    if key not in source_to_combined:
        raise ValueError(f"来源注释没有 motif 映射：{key}")
    mapped_source_rows.append({
        "combined_motif_id": source_to_combined[key],
        **row,
    })

# 完整来源关系保留每个数据库的一行，便于审计。
source_relationships = final / "source_motif_TF_relationships.tsv"
with source_relationships.open("w", newline="", encoding="utf-8") as handle:
    fields = list(mapped_source_rows[0])
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(mapped_source_rows)

# pySCENIC 注释中，相同 combined motif–TF 只保留一行并汇总来源。
by_pair = defaultdict(list)
for row in mapped_source_rows:
    by_pair[(row["combined_motif_id"], row["gene_name"])].append(row)

annotation_fields = [
    "#motif_id", "motif_name", "motif_description", "source_name",
    "source_version", "gene_name", "motif_similarity_qvalue",
    "similar_motif_id", "similar_motif_description", "orthologous_identity",
    "orthologous_gene_name", "orthologous_species", "description",
]

combined_annotations = []
for (motif_id, gene_name), rows in sorted(by_pair.items()):
    combined_annotations.append({
        "#motif_id": motif_id,
        "motif_name": join_unique(rows, "source_motif_id"),
        "motif_description": join_unique(rows, "motif_description"),
        "source_name": join_unique(rows, "source_name"),
        "source_version": join_unique(rows, "source_version"),
        "gene_name": gene_name,
        "motif_similarity_qvalue": numeric_min(rows, "motif_similarity_qvalue"),
        "similar_motif_id": join_unique(rows, "similar_motif_id"),
        "similar_motif_description": join_unique(rows, "similar_motif_description"),
        "orthologous_identity": numeric_max(rows, "orthologous_identity"),
        "orthologous_gene_name": join_unique(rows, "orthologous_gene_name"),
        "orthologous_species": join_unique(rows, "orthologous_species"),
        "description": " | ".join(sorted({
            f"[{row['source_key']}] {row['description']}" for row in rows
        })),
    })

annotations_out = final / "motif_annotations.tbl"
with annotations_out.open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=annotation_fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(combined_annotations)


# ============================================================
# 3. 保存 motif、TF、来源清单和候选 TF 并集
# ============================================================

motif_ids = sorted(matrices)
motif_tfs = sorted({row["gene_name"] for row in combined_annotations})

(final / "motifs_list.txt").write_text("\n".join(motif_ids) + "\n", encoding="utf-8")
(final / "motif_supported_TF_list.txt").write_text(
    "\n".join(motif_tfs) + "\n", encoding="utf-8"
)

candidate_tfs = set(motif_tfs)
candidate_tfs |= read_lines_if_exists(plant_final / "all_TF_catalog_MSU7.txt")
candidate_tfs |= read_lines_if_exists(cisbp_final / "all_TF_catalog_MSU7.txt")
(final / "all_candidate_TF_list.txt").write_text(
    "\n".join(sorted(candidate_tfs)) + "\n", encoding="utf-8"
)

equivalence_by_combined = defaultdict(list)
for row in equivalence:
    equivalence_by_combined[row["combined_motif_id"]].append(row)

manifest_rows = []
for motif_id in motif_ids:
    source_rows = equivalence_by_combined[motif_id]
    pair_rows = [row for row in combined_annotations if row["#motif_id"] == motif_id]
    manifest_rows.append({
        "motif_id": motif_id,
        "source_databases": join_unique(source_rows, "source_key"),
        "source_motif_ids": join_unique(source_rows, "source_motif_id"),
        "source_motif_count": len(source_rows),
        "TF_count": len({row["gene_name"] for row in pair_rows}),
        "matrix_fingerprint": source_rows[0]["matrix_fingerprint"],
        "output_cb": str(cb_dir / f"{motif_id}.cb"),
    })

manifest_out = final / "motif_source_manifest.tsv"
with manifest_out.open("w", newline="", encoding="utf-8") as handle:
    fields = list(manifest_rows[0])
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(manifest_rows)

# Step 2 的完整 motif 等价关系也是 final 的重要审计文件。
shutil.copyfile(equivalence_file, final / "source_motif_to_combined_motif.tsv")

source_pairs = {
    (row["source_key"], row["source_motif_id"], row["gene_name"])
    for row in mapped_source_rows
}
combined_pairs = {
    (row["#motif_id"], row["gene_name"]) for row in combined_annotations
}
cross_supported_pairs = sum(
    len({row["source_key"] for row in rows}) > 1 for rows in by_pair.values()
)

summary = [
    f"合并前来源 motif 文件：{len(equivalence)}",
    f"合并后唯一 motif 数学矩阵：{len(motif_ids)}",
    f"合并前来源 motif–TF 关系：{len(source_pairs)}",
    f"合并后唯一 motif–TF 关系：{len(combined_pairs)}",
    f"同时受两个数据库支持的 motif–TF 关系：{cross_supported_pairs}",
    f"具有 motif 支持的 MSU7 TF：{len(motif_tfs)}",
    f"GRN 候选 TF 并集：{len(candidate_tfs)}",
]
(final / "summary.txt").write_text("\n".join(summary) + "\n", encoding="utf-8")

print("\n".join(summary))
print(f"motif 目录：{cb_dir}")
print(f"motif 注释：{annotations_out}")
print(f"来源关系：{source_relationships}")
print(f"来源清单：{manifest_out}")
print(f"统计摘要：{final / 'summary.txt'}")

