#!/usr/bin/env python3
"""03-3：核对 PlantTFDB 关系、矩阵与水稻基因集合，生成可用关系表。

输入（config.yaml）：outputs.plant_records、outputs.plant_matrices、inputs.msu7_gtf、
                    outputs.tss（Step 01 的 gene_id_map.tsv）。
输出（config.yaml）：outputs.plant_checked；查看 03_excluded_records.tsv 和 03_summary.txt。

v2 审查后的改动：
- 旧版只核对 osa1_r7.all_models.gtf（55,803 个基因）。但后面 cisTarget 排序库的基因来自
  Step 01 的 TSS 序列（genes.gtf.gz，55,986 个基因）。TF 若不在 TSS 基因集合里，
  pySCENIC 无法使用它的 motif 注释。v2 同时核对两套集合，任何一个缺失都排除并写明原因。
- 01 新增的 origin_gene / origin_species 一并保留。
- 合并逻辑不变：只合并完全相同的 Matrix_id–MSU7 TF 关系。
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config_utils import load_config, new_output_dir

cfg = load_config()
step_out = new_output_dir(cfg["outputs"]["plant_checked"])

import csv
import gzip
import re
from collections import defaultdict


def normalize_msu7(value):
    gene = re.sub(r"\.\d+$", "", value.strip())
    return gene.replace("LOC_Os", "LOC-Os", 1)


def read_gtf_genes(path):
    genes = set()
    opener = gzip.open if path.suffix == ".gz" else open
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


def read_tss_genes(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return {row["scenic_gene_id"].strip() for row in csv.DictReader(handle, delimiter="\t")}


def join_unique(rows, field):
    return ";".join(sorted({row[field] for row in rows if row[field]}))


gtf = Path(cfg["inputs"]["msu7_gtf"])
tss_map = Path(cfg["outputs"]["tss"]) / "gene_id_map.tsv"
relations_file = Path(cfg["outputs"]["plant_records"]) / "01_motif_TF_records.tsv"
catalog_file = Path(cfg["outputs"]["plant_records"]) / "01_all_TF_catalog_MSU7.txt"
matrices_file = Path(cfg["outputs"]["plant_matrices"]) / "02_motif_matrices.tsv"

relations_out = step_out / "03_motif_TF_unique.tsv"
matrices_out = step_out / "03_motif_matrices_valid.tsv"
motifs_out = step_out / "03_motifs_list.txt"
motif_tfs_out = step_out / "03_motif_supported_TF_list.txt"
all_tfs_out = step_out / "03_all_TF_catalog_MSU7.txt"
excluded_out = step_out / "03_excluded_records.tsv"
summary_out = step_out / "03_summary.txt"

for path in (relations_file, catalog_file, matrices_file, gtf, tss_map):
    if not path.is_file():
        raise FileNotFoundError(f"找不到输入文件：{path}")

msu7_genes = read_gtf_genes(gtf)
tss_genes = read_tss_genes(tss_map)
if not msu7_genes or not tss_genes:
    raise ValueError("MSU7 GTF 或 TSS 基因集合为空")

with relations_file.open(newline="", encoding="utf-8-sig") as handle:
    relations = list(csv.DictReader(handle, delimiter="\t"))
with matrices_file.open(newline="", encoding="utf-8-sig") as handle:
    matrix_rows = list(csv.DictReader(handle, delimiter="\t"))

matrix_ids = {row["matrix_id"] for row in matrix_rows}
positions = defaultdict(list)
for row in matrix_rows:
    positions[row["matrix_id"]].append(int(row["position"]))
for matrix_id, values in positions.items():
    if values != list(range(1, len(values) + 1)):
        raise ValueError(f"{matrix_id} 的 position 不连续或顺序错乱")


# ============================================================
# 1. 分类可用和不可用记录
# ============================================================

usable, excluded = [], []
for row in relations:
    reasons = []
    if row["MSU7_gene_id"] not in msu7_genes:
        reasons.append("TF_not_in_MSU7_GTF")
    if row["MSU7_gene_id"] not in tss_genes:
        reasons.append("TF_not_in_TSS_gene_set")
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

carry = ["source_gene_id", "family", "species", "method", "datasource",
         "datasource_id", "evidence_class", "origin_gene", "origin_species"]
unique_rows = []
for (matrix_id, gene_id), group in sorted(grouped.items()):
    unique_rows.append({
        "matrix_id": matrix_id,
        "MSU7_gene_id": gene_id,
        **{field: join_unique(group, field) for field in carry},
        "source_record_count": len(group),
    })
if any(";" in row["evidence_class"] for row in unique_rows):
    raise ValueError("同一 motif–TF 关系出现了多种证据等级，需要人工确认")

with relations_out.open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(unique_rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(unique_rows)

with excluded_out.open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(relations[0]) + ["exclusion_reason"],
                            delimiter="\t")
    writer.writeheader()
    writer.writerows(excluded)


# ============================================================
# 3. 保存有效矩阵、motif 列表和 TF 列表
# ============================================================

valid_matrix_ids = sorted({row["matrix_id"] for row in unique_rows})
valid_set = set(valid_matrix_ids)
with matrices_out.open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=["matrix_id", "position", "A", "C", "G", "T"],
                            delimiter="\t")
    writer.writeheader()
    writer.writerows(row for row in matrix_rows if row["matrix_id"] in valid_set)

motifs_out.write_text("\n".join(valid_matrix_ids) + "\n", encoding="utf-8")
motif_tfs = sorted({row["MSU7_gene_id"] for row in unique_rows})
motif_tfs_out.write_text("\n".join(motif_tfs) + "\n", encoding="utf-8")

all_catalog_tfs = {line.strip() for line in catalog_file.read_text(encoding="utf-8").splitlines()
                   if line.strip()}
valid_catalog_tfs = sorted(all_catalog_tfs & msu7_genes & tss_genes)
all_tfs_out.write_text("\n".join(valid_catalog_tfs) + "\n", encoding="utf-8")

summary_lines = [
    f"MSU7 GTF 基因：{len(msu7_genes)}",
    f"TSS 基因集合（Step 01）：{len(tss_genes)}",
    f"Step 1 TF–motif 关系：{len(relations)}",
    f"排除的关系：{len(excluded)}",
    f"最终唯一 motif–TF 关系：{len(unique_rows)}",
    f"最终不同 Matrix_id：{len(valid_matrix_ids)}",
    f"最终 motif 支持的 MSU7 TF：{len(motif_tfs)}",
    f"全部候选 TF：{len(all_catalog_tfs)}；同时存在于 MSU7 GTF 和 TSS 集合：{len(valid_catalog_tfs)}",
    f"完全相同关系被合并的额外行：{len(usable) - len(unique_rows)}",
]
summary_out.write_text("\n".join(summary_lines) + "\n", encoding="utf-8")
print("\n".join(summary_lines))
print(f"最终关系表：{relations_out}")
print(f"排除记录：{excluded_out}")
