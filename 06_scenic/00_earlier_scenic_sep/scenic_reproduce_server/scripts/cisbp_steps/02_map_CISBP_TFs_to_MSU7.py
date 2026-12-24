#!/usr/bin/env python3
"""
CIS-BP 3.10 整理第 2 步：映射到 MSU7，并保留一对多的全部候选。

意义：
    CIS-BP 中混有 LOC_Os、RAP-DB 的 OS... ID 和其他名称。
    pySCENIC 要求 TF 名与表达矩阵基因名完全一致，因此本脚本统一转换为
    LOC-Os...。如果一个 RAP ID 对应多个 MSU7 locus，则每个候选各占
    一行，并继承该 TF 的全部 motif。

输入：
    1. work/01_motif_TF_records.tsv
    2. RAP-MSU.txt.gz
    3. osa1_r7.all_models.gtf

输出：
    1. work/02_TF_to_MSU7_all_candidates.tsv
       一行表示一个 CIS-BP TF_ID 与一个 MSU7 locus。
    2. work/02_motif_TF_all_candidates.tsv
       一行表示一个 motif、一个 CIS-BP TF_ID 和一个 MSU7 locus。
    3. work/02_unresolved_TFs.tsv
       没有可用 MSU7 映射的 TF。
    4. work/02_summary.txt

注意：
    一个 motif 对应多个 TF 是正常现象，本脚本不会按 motif 去重。
    一对多映射使用 candidate_assignment=all_ambiguous_candidates 标记，
    便于以后与唯一映射结果分开解释。
"""

import csv
import gzip
import re
from collections import Counter, defaultdict
from pathlib import Path


# ============================================================
# 1. 输入和输出路径
# ============================================================

ROOT = Path("/public/home/liuzhongpeng/rice_singlecell_atlas")
CISBP = ROOT / "scenic_reproduce/reference/CISBP_3.10_rice"

RECORDS = CISBP / "work/01_motif_TF_records.tsv"
RAP_MSU = (
    ROOT / "scenic_reproduce/reference/MSU7_motif_inputs/04_MSU7_ID_mapping/RAP-MSU.txt.gz"
)
MSU7_GTF = ROOT / "reference/MSU7/raw/osa1_r7.all_models.gtf"

OUTPUT_MAPPING = CISBP / "work/02_TF_to_MSU7_all_candidates.tsv"
OUTPUT_RELATIONS = CISBP / "work/02_motif_TF_all_candidates.tsv"
UNRESOLVED = CISBP / "work/02_unresolved_TFs.tsv"
SUMMARY = CISBP / "work/02_summary.txt"

for path in (RECORDS, RAP_MSU, MSU7_GTF):
    if not path.is_file():
        raise FileNotFoundError(f"找不到输入文件：{path}")


# ============================================================
# 2. ID 标准化函数
# ============================================================

MSU_PATTERN = re.compile(r"LOC[-_]Os(\d{2})g(\d+)(?:\.\d+)?", re.IGNORECASE)
RAP_PATTERN = re.compile(r"OS(\d{2})G(\d{7})(?:-\d+)?", re.IGNORECASE)


def open_text(path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open(encoding="utf-8")


def normalize_msu(value):
    """LOC_Os01g01010.1 → LOC-Os01g01010。"""
    match = MSU_PATTERN.search(value or "")
    return f"LOC-Os{match.group(1)}g{match.group(2)}" if match else None


def normalize_rap(value):
    """OS01G0100100 → Os01g0100100。"""
    match = RAP_PATTERN.search(value or "")
    return f"Os{match.group(1)}g{match.group(2)}" if match else None


# ============================================================
# 3. 读取 MSU7 基因和 RAP–MSU 对照表
# ============================================================

msu7_genes = set()
with open_text(MSU7_GTF) as handle:
    for line in handle:
        if line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) >= 9:
            gene = normalize_msu(fields[8])
            if gene:
                msu7_genes.add(gene)

if not msu7_genes:
    raise ValueError(f"没有从 MSU7 GTF 读取到 LOC_Os 基因：{MSU7_GTF}")

rap_to_msu = defaultdict(set)
with open_text(RAP_MSU) as handle:
    for line in handle:
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 2:
            continue
        rap = normalize_rap(fields[0])
        if not rap:
            continue
        for field in fields[1:]:
            for value in field.split(","):
                msu = normalize_msu(value.strip())
                if msu:
                    rap_to_msu[rap].add(msu)

if not rap_to_msu:
    raise ValueError(f"RAP–MSU 对照表为空：{RAP_MSU}")


# ============================================================
# 4. 把 TF–motif 记录汇总成“一行一个 CIS-BP TF_ID”
# ============================================================

tf_data = {}
relation_count = 0

with RECORDS.open(newline="", encoding="utf-8-sig") as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    required = {
        "TF_ID", "Motif_ID", "TF_DBID", "TF_Name",
        "TF_Species", "TF_Status", "Family_Name",
    }
    missing = required - set(reader.fieldnames or [])
    if missing:
        raise ValueError(f"第 1 步结果缺少字段：{sorted(missing)}")

    for row in reader:
        relation_count += 1
        tf_id = row["TF_ID"].strip()
        if not tf_id:
            raise ValueError(f"第 {relation_count + 1} 行 TF_ID 为空")

        if tf_id not in tf_data:
            tf_data[tf_id] = {
                "TF_DBID": set(), "TF_Name": set(), "TF_Species": set(),
                "Family_Name": set(), "statuses": set(), "motifs": set(),
                "direct": set(), "inferred": set(),
            }

        item = tf_data[tf_id]
        for field in ("TF_DBID", "TF_Name", "TF_Species", "Family_Name"):
            if row[field].strip():
                item[field].add(row[field].strip())

        status = row["TF_Status"].strip()
        motif = row["Motif_ID"].strip()
        item["statuses"].add(status)
        item["motifs"].add(motif)
        item["direct" if status == "D" else "inferred"].add(motif)


# ============================================================
# 5. 映射 TF；一对多时保留全部候选
# ============================================================

audit_rows = []
expanded_mapping = []
genes_by_tf = {}

for tf_id in sorted(tf_data):
    item = tf_data[tf_id]
    identifiers = sorted(item["TF_DBID"] | item["TF_Name"])

    candidates = {normalize_msu(value) for value in identifiers}
    candidates.discard(None)

    if candidates:
        method = "direct_MSU_identifier"
        source_ids = [value for value in identifiers if normalize_msu(value)]
    else:
        rap_ids = {normalize_rap(value) for value in identifiers}
        rap_ids.discard(None)
        candidates = set()
        for rap in rap_ids:
            candidates.update(rap_to_msu.get(rap, set()))
        method = "official_RAP_MSU_mapping" if rap_ids else "no_safe_mapping"
        source_ids = sorted(rap_ids) if rap_ids else identifiers

    if not candidates:
        status = "unresolved_symbol" if method == "no_safe_mapping" else "unmapped_rap"
    elif len(candidates) > 1:
        status = "ambiguous"
    elif next(iter(candidates)) not in msu7_genes:
        status = "not_in_msu7_gtf"
    else:
        status = "mapped"

    base = {
        "TF_ID": tf_id,
        "TF_DBID": ";".join(sorted(item["TF_DBID"])),
        "TF_Name": ";".join(sorted(item["TF_Name"])),
        "TF_Species": ";".join(sorted(item["TF_Species"])),
        "Family_Name": ";".join(sorted(item["Family_Name"])),
        "TF_Status": ";".join(sorted(item["statuses"])),
        "motif_count": len(item["motifs"]),
        "direct_motif_count": len(item["direct"]),
        "inferred_motif_count": len(item["inferred"]),
        "source_identifier": ";".join(source_ids),
        "mapping_method": method,
        "mapping_status": status,
        "mapping_candidates": ";".join(sorted(candidates)),
    }
    audit_rows.append(base)

    if status not in {"mapped", "ambiguous"}:
        continue

    selected = sorted(candidates)
    genes_by_tf[tf_id] = selected
    assignment = "unique_mapping" if status == "mapped" else "all_ambiguous_candidates"

    for number, gene in enumerate(selected, start=1):
        row = dict(base)
        row.update({
            "MSU7_gene_id": gene,
            "candidate_assignment": assignment,
            "candidate_number": number,
            "candidate_total": len(selected),
            "candidate_in_msu7_gtf": gene in msu7_genes,
        })
        expanded_mapping.append(row)


# ============================================================
# 6. 把每个 TF 的 motif 分配给全部 MSU7 候选
# ============================================================

expanded_relations = []
used_source_relations = 0

with RECORDS.open(newline="", encoding="utf-8-sig") as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    relation_fields = list(reader.fieldnames or [])

    for row in reader:
        tf_id = row["TF_ID"].strip()
        candidates = genes_by_tf.get(tf_id, [])
        if not candidates:
            continue

        used_source_relations += 1
        assignment = (
            "unique_mapping" if len(candidates) == 1
            else "all_ambiguous_candidates"
        )

        for number, gene in enumerate(candidates, start=1):
            output_row = dict(row)
            output_row.update({
                "gene_name": gene,
                "candidate_assignment": assignment,
                "candidate_number": number,
                "candidate_total": len(candidates),
            })
            expanded_relations.append(output_row)


# ============================================================
# 7. 输出结果和统计摘要
# ============================================================

mapping_fields = list(expanded_mapping[0])
with OUTPUT_MAPPING.open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=mapping_fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(expanded_mapping)

relation_output_fields = relation_fields + [
    "gene_name", "candidate_assignment", "candidate_number", "candidate_total"
]
with OUTPUT_RELATIONS.open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(
        handle, fieldnames=relation_output_fields, delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(expanded_relations)

unresolved_rows = [
    row for row in audit_rows if row["mapping_status"] not in {"mapped", "ambiguous"}
]
audit_fields = list(audit_rows[0])
with UNRESOLVED.open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=audit_fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(unresolved_rows)

status_count = Counter(row["mapping_status"] for row in audit_rows)
included_tfs = set(genes_by_tf)
included_genes = {
    gene for candidates in genes_by_tf.values() for gene in candidates
}

summary_lines = [
    f"第 1 步 TF–motif 记录：{relation_count}",
    f"不同 CIS-BP TF_ID：{len(audit_rows)}",
    f"唯一映射 TF_ID：{status_count['mapped']}",
    f"一对多 TF_ID（全部候选均保留）：{status_count['ambiguous']}",
    f"纳入结果的 TF_ID：{len(included_tfs)}",
    f"展开后的 TF–MSU7 映射行数：{len(expanded_mapping)}",
    f"不同 MSU7 locus：{len(included_genes)}",
    f"具有 MSU7 候选的原始 TF–motif 关系：{used_source_relations}",
    f"展开后的 motif–TF–MSU7 关系：{len(expanded_relations)}",
    f"RAP ID 无对应关系：{status_count['unmapped_rap']}",
    f"基因符号或其他 ID 未解决：{status_count['unresolved_symbol']}",
    f"候选 ID 不在 MSU7 GTF：{status_count['not_in_msu7_gtf']}",
    f"映射表：{OUTPUT_MAPPING}",
    f"关系表：{OUTPUT_RELATIONS}",
    f"未解决表：{UNRESOLVED}",
]

SUMMARY.write_text("\n".join(summary_lines) + "\n", encoding="utf-8")
print("\n".join(summary_lines))
print(f"统计摘要：{SUMMARY}")
