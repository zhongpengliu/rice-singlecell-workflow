#!/usr/bin/env python3
"""03-4：生成 PlantTFDB 的 .cb motif 文件、motif 列表和 pySCENIC 注释表。

输入（config.yaml）：outputs.plant_checked；只读参考 outputs.cisbp_final（重叠审计）。
输出（config.yaml）：outputs.plant_final；查看 summary.txt 和 motif_annotations.tbl。

v2 审查后的改动：
1. orthologous_identity 改为证据等级标记，与 02 CIS-BP v2 一致：
     rice_direct = 1.0；cross_species_transfer = 0.5（旧版为 1 / 0）。
   pySCENIC 0.12.1 过滤条件是 identity >= --min_orthologous_identity（默认 0），
   所以两类都会参与；regulon 的 score = NES × identity，旧版 0 会把转移 motif 的分数乘成 0。
   只看直接证据的敏感性分析：ctx 加 --min_orthologous_identity 1。
2. 来源基因/物种直接用 01 解析好的 origin_gene / origin_species。
3. 增加与 CIS-BP 04 相同的一致性检查，并统计 identity 分布。
4. 新增 cisbp_overlap_audit.tsv（只记录，不删除任何 motif）：每个 PlantTFDB motif 与
   CIS-BP 中同一 TF 的 motif 比较最小距离，供下一步合并去重时决定。

保持不变（已审查，理由见 00_notes/03_planttfdb_review.md）：
- 每个位置先归一化，再乘 1000 写成 .cb（与 CIS-BP 完全相同，保证两库伪计数效果一致）；
- 不额外加 pseudocount，列顺序 A C G T，方向沿用 MEME 的 5'→3'（Cluster-Buster 自动扫双链）。
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config_utils import load_config, new_output_dir

cfg = load_config()
step_out = new_output_dir(cfg["outputs"]["plant_final"])

import csv
import math
import re
import shutil
from collections import Counter, defaultdict

FREQUENCY_SCALE = 1000.0
IDENTITY = {"rice_direct": 1.0, "cross_species_transfer": 0.5}


def output_motif_id(matrix_id):
    safe = re.sub(r"[^A-Za-z0-9_.-]", "_", matrix_id)
    return f"PlantTFDB_{safe}"


work = Path(cfg["outputs"]["plant_checked"])
outdir = step_out
cb_dir = outdir / "motifs_cb_format"
relations_file = work / "03_motif_TF_unique.tsv"
matrices_file = work / "03_motif_matrices_valid.tsv"
catalog_file = work / "03_all_TF_catalog_MSU7.txt"

for path in (relations_file, matrices_file, catalog_file):
    if not path.is_file():
        raise FileNotFoundError(f"找不到输入文件：{path}")

cb_dir.mkdir(parents=True)

with relations_file.open(newline="", encoding="utf-8-sig") as handle:
    relations = list(csv.DictReader(handle, delimiter="\t"))
with matrices_file.open(newline="", encoding="utf-8-sig") as handle:
    matrix_rows = list(csv.DictReader(handle, delimiter="\t"))


# ============================================================
# 1. 每个唯一 Matrix_id 转成一个 .cb 文件（逐位置归一化 × 1000）
# ============================================================

matrices = defaultdict(list)
for row in matrix_rows:
    values = [float(row[base]) for base in "ACGT"]
    if not all(math.isfinite(v) and v >= 0 for v in values):
        raise ValueError(f"{row['matrix_id']} 存在非法概率")
    total = sum(values)
    if total <= 0:
        raise ValueError(f"{row['matrix_id']} 存在概率和为 0 的位置")
    matrices[row["matrix_id"]].append(
        (int(row["position"]), [v / total * FREQUENCY_SCALE for v in values], total))

source_to_output = {}
cb_matrix = {}
audit_rows = []
for matrix_id in sorted(matrices):
    rows = sorted(matrices[matrix_id])
    motif_id = output_motif_id(matrix_id)
    if motif_id in cb_matrix:
        raise ValueError(f"motif ID 清洗后重名：{motif_id}")
    source_to_output[matrix_id] = motif_id
    cb_matrix[motif_id] = [values for _, values, _ in rows]
    cb_path = cb_dir / f"{motif_id}.cb"
    with cb_path.open("w", encoding="utf-8") as handle:
        handle.write(f">{motif_id}\n")
        for _, values, _ in rows:
            handle.write("\t".join(f"{v:.6f}" for v in values) + "\n")
    sums = [t for _, _, t in rows]
    audit_rows.append({
        "source_motif_id": matrix_id,
        "output_motif_id": motif_id,
        "motif_length": len(rows),
        "original_min_row_sum": f"{min(sums):.8g}",
        "original_max_row_sum": f"{max(sums):.8g}",
        "zero_cells": sum(v == 0 for _, vals, _ in rows for v in vals),
        "frequency_scale": f"{FREQUENCY_SCALE:g}",
        "source_pwm": str(Path(cfg["inputs"]["plant_meme"])),
        "output_cb": str(cb_path),
    })

audit_file = outdir / "conversion_audit.tsv"
with audit_file.open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(audit_rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(audit_rows)


# ============================================================
# 2. 完整关系表 + pySCENIC motif_annotations.tbl
# ============================================================

annotation_fields = [
    "#motif_id", "motif_name", "motif_description", "source_name",
    "source_version", "gene_name", "motif_similarity_qvalue",
    "similar_motif_id", "similar_motif_description", "orthologous_identity",
    "orthologous_gene_name", "orthologous_species", "description",
]
relationship_rows, annotation_rows = [], []
for row in relations:
    matrix_id = row["matrix_id"]
    if matrix_id not in source_to_output:
        raise ValueError(f"关系表中的 {matrix_id} 没有有效矩阵")
    evidence = row["evidence_class"]
    if evidence not in IDENTITY:
        raise ValueError(f"未知证据等级：{evidence}")
    motif_id = source_to_output[matrix_id]
    description = (
        f"PlantTFDB v5.0 Osj; evidence={evidence}; method={row['method']}; "
        f"datasource={row['datasource']}; datasource_id={row['datasource_id']}"
    )
    relationship_rows.append({
        "motif_id": motif_id,
        "source_motif_id": matrix_id,
        "gene_name": row["MSU7_gene_id"],
        "source_gene_id": row["source_gene_id"],
        "family": row["family"],
        "evidence_class": evidence,
        "orthologous_identity": IDENTITY[evidence],
        "origin_gene": row["origin_gene"],
        "origin_species": row["origin_species"],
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
        "motif_similarity_qvalue": 0,          # 直接注释，不经 motif 相似性推断
        "similar_motif_id": "None",
        "similar_motif_description": "None",
        "orthologous_identity": IDENTITY[evidence],   # 证据等级标记，不是序列一致度
        "orthologous_gene_name": row["origin_gene"],
        "orthologous_species": row["origin_species"],
        "description": description,
    })

annotation_rows.sort(key=lambda r: (r["#motif_id"], r["gene_name"]))
relationship_rows.sort(key=lambda r: (r["motif_id"], r["gene_name"]))

relationships_file = outdir / "motif_TF_relationships.tsv"
with relationships_file.open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(relationship_rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(relationship_rows)

annotations_file = outdir / "motif_annotations.tbl"
with annotations_file.open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=annotation_fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(annotation_rows)


# ============================================================
# 3. 列表、来源清单
# ============================================================

motif_ids = sorted(source_to_output.values())
tf_ids = sorted({r["gene_name"] for r in relationship_rows})
(outdir / "motifs_list.txt").write_text("\n".join(motif_ids) + "\n", encoding="utf-8")
(outdir / "motif_supported_TF_list.txt").write_text("\n".join(tf_ids) + "\n", encoding="utf-8")
shutil.copyfile(catalog_file, outdir / "all_TF_catalog_MSU7.txt")

by_motif = defaultdict(list)
for r in relationship_rows:
    by_motif[r["motif_id"]].append(r)
manifest_rows = [{
    "motif_id": source_to_output[m],
    "source_motif_id": m,
    "source_name": "PlantTFDB",
    "source_version": "v5.0",
    "evidence_levels": ";".join(sorted({x["evidence_class"] for x in by_motif[source_to_output[m]]})),
    "TF_count": len({x["gene_name"] for x in by_motif[source_to_output[m]]}),
    "source_PWM": str(Path(cfg["inputs"]["plant_meme"])),
    "output_cb": str(cb_dir / f"{source_to_output[m]}.cb"),
} for m in sorted(source_to_output)]
manifest_file = outdir / "motif_source_manifest.tsv"
with manifest_file.open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(manifest_rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(manifest_rows)


# ============================================================
# 4. 一致性检查（与 CIS-BP 04 相同）
# ============================================================

cb_ids = {p.stem for p in cb_dir.glob("*.cb")}
annotation_motifs = {r["#motif_id"] for r in annotation_rows}
annotation_tfs = {r["gene_name"] for r in annotation_rows}
annotation_pairs = {(r["#motif_id"], r["gene_name"]) for r in annotation_rows}
if set(motif_ids) != annotation_motifs:
    raise RuntimeError("motif list 与 annotations.tbl 的 motif ID 不一致")
if set(motif_ids) != cb_ids:
    raise RuntimeError("motif list 与 motifs_cb_format/ 中的 .cb ID 不一致")
if set(tf_ids) != annotation_tfs:
    raise RuntimeError("TF list 与 annotations.tbl 的 gene_name 不一致")
if len(annotation_pairs) != len(annotation_rows):
    raise RuntimeError("annotations.tbl 中存在重复 motif–TF 组合")


# ============================================================
# 5. 与 CIS-BP（02 的结果）重叠审计：只记录，不删除
# ============================================================

def reverse_complement(mat):
    return [row[::-1] for row in mat[::-1]]


def best_distance(a, b):
    """两个频率矩阵（各行和为 1）在双链、无缺口滑动对齐下的最小平均绝对差。
    重叠至少 max(5, 较短长度-2) 个位置；0 表示完全相同。"""
    best = float("inf")
    need = max(5, min(len(a), len(b)) - 2)
    for bb in (b, reverse_complement(b)):
        for off in range(-(len(bb) - 1), len(a)):
            pairs = [(a[i], bb[i - off]) for i in range(len(a)) if 0 <= i - off < len(bb)]
            if len(pairs) < need:
                continue
            d = sum(abs(x - y) for p, q in pairs for x, y in zip(p, q)) / (4 * len(pairs))
            best = min(best, d)
    return best


def read_cb(path):
    rows = [list(map(float, l.split())) for l in path.read_text(encoding="utf-8").splitlines()[1:] if l.strip()]
    return [[v / sum(r) for v in r] for r in rows]


cisbp_dir = Path(cfg["outputs"]["cisbp_final"])
overlap_counts = Counter()
overlap_rows = []
if (cisbp_dir / "motif_annotations.tbl").is_file():
    cis_by_tf = defaultdict(list)
    with (cisbp_dir / "motif_annotations.tbl").open(newline="", encoding="utf-8") as handle:
        for r in csv.DictReader(handle, delimiter="\t"):
            cis_by_tf[r["gene_name"]].append((r["#motif_id"], r["orthologous_identity"]))
    cache = {}
    for r in relationship_rows:
        mine = [[v / FREQUENCY_SCALE for v in row] for row in cb_matrix[r["motif_id"]]]
        best = (float("inf"), "None", "NA")
        for cis_id, cis_identity in cis_by_tf.get(r["gene_name"], []):
            if cis_id not in cache:
                cache[cis_id] = read_cb(cisbp_dir / "motifs_cb_format" / f"{cis_id}.cb")
            d = best_distance(mine, cache[cis_id])
            if d < best[0]:
                best = (d, cis_id, cis_identity)
        if best[1] == "None":
            status = "TF_not_in_CISBP"
        elif best[0] < 0.02:
            status = "near_identical"
        elif best[0] < 0.06:
            status = "similar"
        else:
            status = "different"
        overlap_counts[(r["evidence_class"], status)] += 1
        overlap_rows.append({
            "motif_id": r["motif_id"], "gene_name": r["gene_name"],
            "evidence_class": r["evidence_class"],
            "CISBP_motifs_for_TF": len(cis_by_tf.get(r["gene_name"], [])),
            "best_CISBP_motif": best[1], "best_CISBP_identity": best[2],
            "mean_abs_diff": "NA" if best[1] == "None" else f"{best[0]:.4f}",
            "status": status,
        })
    with (outdir / "cisbp_overlap_audit.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(overlap_rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(overlap_rows)


# ============================================================
# 6. 统计
# ============================================================

evidence_counts = Counter(r["evidence_class"] for r in relationship_rows)
identity_counts = Counter(r["orthologous_identity"] for r in annotation_rows)
all_tf_count = len([l for l in (outdir / "all_TF_catalog_MSU7.txt").read_text(encoding="utf-8").splitlines() if l.strip()])
summary_lines = [
    f"最终唯一 motif：{len(motif_ids)}",
    f"生成的 .cb 文件：{len(cb_ids)}",
    f"最终 motif 支持的 MSU7 TF：{len(tf_ids)}",
    f"最终 motif–TF 注释：{len(annotation_rows)}",
    f"水稻直接证据关系：{evidence_counts['rice_direct']}",
    f"跨物种转移关系：{evidence_counts['cross_species_transfer']}",
    f"orthologous_identity=1.0（直接证据）：{identity_counts.get(1.0, 0)}",
    f"orthologous_identity=0.5（跨物种转移）：{identity_counts.get(0.5, 0)}",
    f"全部候选 MSU7 TF：{all_tf_count}",
    f"频数缩放总和：{FREQUENCY_SCALE:g}（未加 pseudocount）",
]
if overlap_rows:
    summary_lines.append("与 CIS-BP 同一 TF 的 motif 比较（只记录，不删除）：")
    for (ev, st), n in sorted(overlap_counts.items()):
        summary_lines.append(f"  {ev} / {st}：{n}")
else:
    summary_lines.append("未找到 CIS-BP 结果，跳过重叠审计")
(outdir / "summary.txt").write_text("\n".join(summary_lines) + "\n", encoding="utf-8")
print("\n".join(summary_lines))
print(f"motif 目录：{cb_dir}")
print(f"注释表：{annotations_file}")
print(f"统计摘要：{outdir / 'summary.txt'}")
