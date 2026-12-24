#!/usr/bin/env python3
"""
PlantTFDB v5 整理第 4 步：生成 Cluster-Buster motif 和 pySCENIC 注释。

意义：
    将 Step 3 检查通过的 259 个唯一概率矩阵转换成 .cb 文件，并把全部
    269 条 motif–MSU7 TF 关系写入 annotations.tbl。后续三库合并时只读取
    final/，不再读取 PlantTFDB 的 original/ 或 work/。

输入：
    work/03_motif_TF_unique.tsv
    work/03_motif_matrices_valid.tsv
    work/03_all_TF_catalog_MSU7.txt

输出目录：
    final/
        motifs_cb_format/
        motifs_list.txt
        motif_supported_TF_list.txt
        all_TF_catalog_MSU7.txt
        motif_annotations.tbl
        motif_TF_relationships.tsv
        motif_source_manifest.tsv
        conversion_audit.tsv
        summary.txt
"""

import argparse
import csv
import math
import re
import shutil
from collections import Counter, defaultdict
from pathlib import Path


DEFAULT_ROOT = Path(
    "/public/home/liuzhongpeng/rice_singlecell_atlas/"
    "scenic_reproduce/reference/PlantTFDB_v5_rice"
)
FREQUENCY_SCALE = 1000.0


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=DEFAULT_ROOT)
    return parser.parse_args()


def output_motif_id(matrix_id):
    safe = re.sub(r"[^A-Za-z0-9_.-]", "_", matrix_id)
    return f"PlantTFDB_{safe}"


def split_semicolon(value):
    return [item for item in value.split(";") if item]


def transfer_origin(text, default_gene):
    """从 transfer from AT...(Arabidopsis thaliana) 提取来源。"""
    match = re.search(r"transfer from ([^(]+)\(([^)]+)\)", text)
    if match:
        return match.group(1).strip(), match.group(2).strip()
    return default_gene, "see description"


args = parse_args()
root = args.root.expanduser().resolve()
work = root / "work"
outdir = root / "final"
cb_dir = outdir / "motifs_cb_format"

relations_file = work / "03_motif_TF_unique.tsv"
matrices_file = work / "03_motif_matrices_valid.tsv"
catalog_file = work / "03_all_TF_catalog_MSU7.txt"

for path in (relations_file, matrices_file, catalog_file):
    if not path.is_file():
        raise FileNotFoundError(f"找不到输入文件：{path}")

cb_dir.mkdir(parents=True, exist_ok=True)
for old_cb in cb_dir.glob("*.cb"):
    old_cb.unlink()

with relations_file.open(newline="", encoding="utf-8-sig") as handle:
    relations = list(csv.DictReader(handle, delimiter="\t"))

with matrices_file.open(newline="", encoding="utf-8-sig") as handle:
    matrix_rows = list(csv.DictReader(handle, delimiter="\t"))


# ============================================================
# 1. 将每个唯一 Matrix_id 转换成一个 .cb 文件
# ============================================================

matrices = defaultdict(list)
for row in matrix_rows:
    values = [float(row[base]) for base in "ACGT"]
    if not all(math.isfinite(value) and value >= 0 for value in values):
        raise ValueError(f"{row['matrix_id']} 存在非法概率")
    total = sum(values)
    if total <= 0:
        raise ValueError(f"{row['matrix_id']} 存在概率和为 0 的位置")
    normalized = [value / total * FREQUENCY_SCALE for value in values]
    matrices[row["matrix_id"]].append((int(row["position"]), normalized, total))

source_to_output = {}
audit_rows = []
for matrix_id in sorted(matrices):
    rows = sorted(matrices[matrix_id])
    motif_id = output_motif_id(matrix_id)
    source_to_output[matrix_id] = motif_id
    cb_path = cb_dir / f"{motif_id}.cb"

    with cb_path.open("w", encoding="utf-8") as handle:
        handle.write(f">{motif_id}\n")
        for _, values, _ in rows:
            handle.write("\t".join(f"{value:.6f}" for value in values) + "\n")

    row_sums = [total for _, _, total in rows]
    audit_rows.append({
        "source_motif_id": matrix_id,
        "output_motif_id": motif_id,
        "motif_length": len(rows),
        "original_min_row_sum": f"{min(row_sums):.8g}",
        "original_max_row_sum": f"{max(row_sums):.8g}",
        "frequency_scale": f"{FREQUENCY_SCALE:g}",
        "source_pwm": str(root / "original/Osj_TF_binding_motifs.meme.gz"),
        "output_cb": str(cb_path),
    })

audit_file = outdir / "conversion_audit.tsv"
with audit_file.open("w", newline="", encoding="utf-8") as handle:
    fields = list(audit_rows[0])
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(audit_rows)


# ============================================================
# 2. 生成完整关系表和 pySCENIC annotations.tbl
# ============================================================

relationship_rows = []
annotation_rows = []

annotation_fields = [
    "#motif_id", "motif_name", "motif_description", "source_name",
    "source_version", "gene_name", "motif_similarity_qvalue",
    "similar_motif_id", "similar_motif_description", "orthologous_identity",
    "orthologous_gene_name", "orthologous_species", "description",
]

for row in relations:
    matrix_id = row["matrix_id"]
    if matrix_id not in source_to_output:
        raise ValueError(f"关系表中的 {matrix_id} 没有有效矩阵")

    motif_id = source_to_output[matrix_id]
    evidence_levels = split_semicolon(row["evidence_class"])
    direct = "rice_direct" in evidence_levels
    ortholog_gene, ortholog_species = (
        (row["source_gene_id"], "Oryza sativa subsp. japonica")
        if direct else transfer_origin(row["datasource_id"], row["source_gene_id"])
    )
    description = (
        f"PlantTFDB Osj; evidence={row['evidence_class']}; "
        f"method={row['method']}; datasource={row['datasource']}; "
        f"datasource_id={row['datasource_id']}"
    )

    relationship_rows.append({
        "motif_id": motif_id,
        "source_motif_id": matrix_id,
        "gene_name": row["MSU7_gene_id"],
        "source_gene_id": row["source_gene_id"],
        "family": row["family"],
        "evidence_class": row["evidence_class"],
        "method": row["method"],
        "datasource": row["datasource"],
        "datasource_id": row["datasource_id"],
        "source_record_count": row["source_record_count"],
    })

    annotation_rows.append({
        "#motif_id": motif_id,
        "motif_name": matrix_id,
        "motif_description": row["family"],
        "source_name": "PlantTFDB",
        "source_version": "v5.0",
        "gene_name": row["MSU7_gene_id"],
        "motif_similarity_qvalue": 0,
        "similar_motif_id": "None",
        "similar_motif_description": "None",
        "orthologous_identity": 1 if direct else 0,
        "orthologous_gene_name": ortholog_gene,
        "orthologous_species": ortholog_species,
        "description": description,
    })

relationships_file = outdir / "motif_TF_relationships.tsv"
with relationships_file.open("w", newline="", encoding="utf-8") as handle:
    fields = list(relationship_rows[0])
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(relationship_rows)

annotations_file = outdir / "motif_annotations.tbl"
with annotations_file.open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=annotation_fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(annotation_rows)


# ============================================================
# 3. 保存列表、来源清单和最终统计
# ============================================================

motif_ids = sorted(source_to_output.values())
tf_ids = sorted({row["gene_name"] for row in relationship_rows})

(outdir / "motifs_list.txt").write_text("\n".join(motif_ids) + "\n", encoding="utf-8")
(outdir / "motif_supported_TF_list.txt").write_text(
    "\n".join(tf_ids) + "\n", encoding="utf-8"
)
shutil.copyfile(catalog_file, outdir / "all_TF_catalog_MSU7.txt")

relations_by_motif = defaultdict(list)
for row in relationship_rows:
    relations_by_motif[row["motif_id"]].append(row)

manifest_rows = []
for matrix_id in sorted(source_to_output):
    motif_id = source_to_output[matrix_id]
    group = relations_by_motif[motif_id]
    manifest_rows.append({
        "motif_id": motif_id,
        "source_motif_id": matrix_id,
        "source_name": "PlantTFDB",
        "source_version": "v5.0",
        "evidence_levels": ";".join(sorted({x["evidence_class"] for x in group})),
        "TF_count": len({x["gene_name"] for x in group}),
        "source_PWM": str(root / "original/Osj_TF_binding_motifs.meme.gz"),
        "output_cb": str(cb_dir / f"{motif_id}.cb"),
    })

manifest_file = outdir / "motif_source_manifest.tsv"
with manifest_file.open("w", newline="", encoding="utf-8") as handle:
    fields = list(manifest_rows[0])
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(manifest_rows)

evidence_counts = Counter(row["evidence_class"] for row in relationship_rows)
all_tf_count = len({
    line.strip()
    for line in (outdir / "all_TF_catalog_MSU7.txt").read_text(encoding="utf-8").splitlines()
    if line.strip()
})
summary_lines = [
    f"最终唯一 motif：{len(motif_ids)}",
    f"生成的 .cb 文件：{len(list(cb_dir.glob('*.cb')))}",
    f"最终 motif 支持的 MSU7 TF：{len(tf_ids)}",
    f"最终 motif–TF 注释：{len(annotation_rows)}",
    f"水稻直接证据关系：{evidence_counts['rice_direct']}",
    f"跨物种转移关系：{evidence_counts['cross_species_transfer']}",
    f"全部候选 MSU7 TF：{all_tf_count}",
    f"频数缩放总和：{FREQUENCY_SCALE:g}",
]
(outdir / "summary.txt").write_text("\n".join(summary_lines) + "\n", encoding="utf-8")

print("\n".join(summary_lines))
print(f"motif 目录：{cb_dir}")
print(f"注释表：{annotations_file}")
print(f"完整关系表：{relationships_file}")
print(f"来源清单：{manifest_file}")
print(f"转换审计表：{audit_file}")
print(f"统计摘要：{outdir / 'summary.txt'}")

