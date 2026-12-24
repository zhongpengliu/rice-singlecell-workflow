#!/usr/bin/env python3
"""
PlantTFDB v5 整理第 3 步：检查 MSU7 TF、motif 关系和数学矩阵。

意义：
    建库前确认 motif 对应的 TF 确实存在于 MSU7 GTF，并确认每个使用中
    Matrix_id 都有完整概率矩阵。本步不会把“一个 motif 对多个 TF”当成重复；
    只合并 Matrix_id 和 MSU7_gene_id 都完全相同的重复关系。

输入：
    work/01_motif_TF_records.tsv
    work/01_all_TF_catalog_MSU7.txt
    work/02_motif_matrices.tsv
    MSU7 GTF

输出：
    work/03_motif_TF_unique.tsv
    work/03_motif_matrices_valid.tsv
    work/03_motifs_list.txt
    work/03_motif_supported_TF_list.txt
    work/03_all_TF_catalog_MSU7.txt
    work/03_excluded_records.tsv
    work/03_summary.txt
"""

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path


DEFAULT_ROOT = Path(
    "/public/home/liuzhongpeng/rice_singlecell_atlas/"
    "scenic_reproduce/reference/PlantTFDB_v5_rice"
)
DEFAULT_GTF = Path(
    "/public/home/liuzhongpeng/rice_singlecell_atlas/"
    "reference/MSU7/raw/osa1_r7.all_models.gtf"
)


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=DEFAULT_ROOT)
    parser.add_argument("--gtf", type=Path, default=DEFAULT_GTF)
    return parser.parse_args()


def normalize_msu7(value):
    gene = re.sub(r"\.\d+$", "", value.strip())
    return gene.replace("LOC_Os", "LOC-Os", 1)


def read_gtf_genes(path):
    genes = set()
    opener = __import__("gzip").open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            match = re.search(r'gene_id[ ="]+([^"; ]+)', fields[8])
            if match:
                genes.add(normalize_msu7(match.group(1)))
    return genes


def join_unique(rows, field):
    return ";".join(sorted({row[field] for row in rows if row[field]}))


args = parse_args()
root = args.root.expanduser().resolve()
gtf = args.gtf.expanduser().resolve()
work = root / "work"

relations_file = work / "01_motif_TF_records.tsv"
catalog_file = work / "01_all_TF_catalog_MSU7.txt"
matrices_file = work / "02_motif_matrices.tsv"

relations_out = work / "03_motif_TF_unique.tsv"
matrices_out = work / "03_motif_matrices_valid.tsv"
motifs_out = work / "03_motifs_list.txt"
motif_tfs_out = work / "03_motif_supported_TF_list.txt"
all_tfs_out = work / "03_all_TF_catalog_MSU7.txt"
excluded_out = work / "03_excluded_records.tsv"
summary_out = work / "03_summary.txt"

for path in (relations_file, catalog_file, matrices_file, gtf):
    if not path.is_file():
        raise FileNotFoundError(f"找不到输入文件：{path}")

msu7_genes = read_gtf_genes(gtf)
if not msu7_genes:
    raise ValueError(f"未从 GTF 读取到 gene_id：{gtf}")

with relations_file.open(newline="", encoding="utf-8-sig") as handle:
    relations = list(csv.DictReader(handle, delimiter="\t"))

with matrices_file.open(newline="", encoding="utf-8-sig") as handle:
    matrix_rows = list(csv.DictReader(handle, delimiter="\t"))

matrix_ids = {row["matrix_id"] for row in matrix_rows}
positions = defaultdict(list)
for row in matrix_rows:
    positions[row["matrix_id"]].append(int(row["position"]))
for matrix_id, values in positions.items():
    if sorted(values) != list(range(1, len(values) + 1)):
        raise ValueError(f"{matrix_id} 的 position 不连续")


# ============================================================
# 1. 分类可用和不可用记录
# ============================================================

usable = []
excluded = []
for row in relations:
    reasons = []
    if row["MSU7_gene_id"] not in msu7_genes:
        reasons.append("TF_not_in_MSU7_GTF")
    if row["matrix_id"] not in matrix_ids:
        reasons.append("matrix_missing")

    if reasons:
        excluded.append({**row, "exclusion_reason": ";".join(reasons)})
    else:
        usable.append(row)


# ============================================================
# 2. 只合并完全相同的 Matrix_id–MSU7 TF 关系
# ============================================================

grouped = defaultdict(list)
for row in usable:
    grouped[(row["matrix_id"], row["MSU7_gene_id"])].append(row)

unique_rows = []
for (matrix_id, gene_id), group in sorted(grouped.items()):
    unique_rows.append({
        "matrix_id": matrix_id,
        "MSU7_gene_id": gene_id,
        "source_gene_id": join_unique(group, "source_gene_id"),
        "family": join_unique(group, "family"),
        "species": join_unique(group, "species"),
        "method": join_unique(group, "method"),
        "datasource": join_unique(group, "datasource"),
        "datasource_id": join_unique(group, "datasource_id"),
        "evidence_class": join_unique(group, "evidence_class"),
        "source_record_count": len(group),
    })

with relations_out.open("w", newline="", encoding="utf-8") as handle:
    fields = list(unique_rows[0])
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(unique_rows)

excluded_fields = list(relations[0]) + ["exclusion_reason"]
with excluded_out.open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=excluded_fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(excluded)


# ============================================================
# 3. 保存有效矩阵、motif 列表和 TF 列表
# ============================================================

valid_matrix_ids = sorted({row["matrix_id"] for row in unique_rows})
valid_matrix_set = set(valid_matrix_ids)
valid_matrix_rows = [row for row in matrix_rows if row["matrix_id"] in valid_matrix_set]

with matrices_out.open("w", newline="", encoding="utf-8") as handle:
    fields = ["matrix_id", "position", "A", "C", "G", "T"]
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(valid_matrix_rows)

motifs_out.write_text("\n".join(valid_matrix_ids) + "\n", encoding="utf-8")

motif_tfs = sorted({row["MSU7_gene_id"] for row in unique_rows})
motif_tfs_out.write_text("\n".join(motif_tfs) + "\n", encoding="utf-8")

all_catalog_tfs = {
    line.strip() for line in catalog_file.read_text(encoding="utf-8").splitlines()
    if line.strip()
}
valid_catalog_tfs = sorted(all_catalog_tfs & msu7_genes)
all_tfs_out.write_text("\n".join(valid_catalog_tfs) + "\n", encoding="utf-8")

summary_lines = [
    f"MSU7 GTF 基因：{len(msu7_genes)}",
    f"Step 1 TF–motif 关系：{len(relations)}",
    f"排除的关系：{len(excluded)}",
    f"最终唯一 motif–TF 关系：{len(unique_rows)}",
    f"最终不同 Matrix_id：{len(valid_matrix_ids)}",
    f"最终 motif 支持的 MSU7 TF：{len(motif_tfs)}",
    f"全部候选 TF 中存在于 MSU7 GTF：{len(valid_catalog_tfs)}",
    f"完全相同关系被合并的额外行：{len(usable) - len(unique_rows)}",
]
summary_out.write_text("\n".join(summary_lines) + "\n", encoding="utf-8")

print("\n".join(summary_lines))
print(f"最终关系表：{relations_out}")
print(f"有效矩阵：{matrices_out}")
print(f"排除记录：{excluded_out}")
print(f"统计摘要：{summary_out}")

