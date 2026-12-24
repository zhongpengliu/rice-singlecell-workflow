#!/usr/bin/env python3
"""
CIS-BP 3.10 整理第 3 步：合并完全重复的 motif–TF 关系并核对 PWM 文件。

意义：
    第 2 步已经完成 TF ID 映射，并保留了所有一对多 MSU7 候选。因此同一个
    Motif_ID–MSU7_gene_id 组合可能由多个 CIS-BP TF_ID 或多条证据产生。
    pySCENIC 注释表只需要每个 motif–TF 组合保留一行。本脚本先去重并
    汇总证据，再检查每个实际使用的 motif 是否存在且只存在一个 PWM。

    一个 motif 对应多个不同 TF 是正常关系，本脚本会全部保留。只有
    Motif_ID 和 gene_name 同时相同的记录才会合并。

输入：
    1. work/02_motif_TF_all_candidates.tsv
       第 2 步产生的全候选 motif–TF–MSU7 关系。
    2. original/pwms_all_motifs/
       CIS-BP Species Archive 中的原始 PWM 文件目录。

输出：
    1. work/03_motif_TF_unique_all.tsv
       PWM 检查前的全部唯一 Motif_ID–MSU7_gene_id 组合。
    2. work/03_motif_TF_unique.tsv
       只保留具有有效 PWM 的组合，供 Step 04 使用。
    3. work/03_motifs_list.txt
       后续需要转换成 .cb 的 CIS-BP motif ID。
    4. work/03_motif_supported_TF_list.txt
       已映射为 MSU7 格式的候选 TF 列表。
    5. work/03_PWM_inventory.tsv
       每个使用中 motif 的文件和矩阵内容检查结果。
    6. work/03_excluded_motifs.tsv
       因空矩阵而不能建库的 motif 及其受影响 TF。
    7. work/03_summary.txt
       去重和 PWM 检查统计。

本步骤不会生成 .cb，也不会生成最终 pySCENIC annotations.tbl。
"""

import csv
import math
import re
from collections import defaultdict
from pathlib import Path


# ============================================================
# 1. 输入和输出路径
# ============================================================

ROOT = Path(
    "/public/home/liuzhongpeng/rice_singlecell_atlas/"
    "scenic_reproduce/reference/CISBP_3.10_rice"
)

INPUT = ROOT / "work/02_motif_TF_all_candidates.tsv"
PWM_DIR = ROOT / "original/pwms_all_motifs"

OUTPUT_ALL_UNIQUE = ROOT / "work/03_motif_TF_unique_all.tsv"
OUTPUT_UNIQUE = ROOT / "work/03_motif_TF_unique.tsv"
OUTPUT_MOTIFS = ROOT / "work/03_motifs_list.txt"
OUTPUT_TFS = ROOT / "work/03_motif_supported_TF_list.txt"
OUTPUT_PWM = ROOT / "work/03_PWM_inventory.tsv"
OUTPUT_EXCLUDED = ROOT / "work/03_excluded_motifs.tsv"
OUTPUT_SUMMARY = ROOT / "work/03_summary.txt"

for path in (INPUT, PWM_DIR):
    if not path.exists():
        raise FileNotFoundError(f"找不到输入：{path}")


# ============================================================
# 2. 按 Motif_ID + gene_name 汇总重复关系
# ============================================================

# 这些字段用于追溯同一个 motif–gene 组合来自哪些 CIS-BP 记录。
EVIDENCE_FIELDS = [
    "TF_ID",
    "TF_DBID",
    "TF_Name",
    "TF_Species",
    "TF_Status",
    "Family_Name",
    "Motif_DBID",
    "Motif_Type",
    "MSource_Identifier",
    "MSource_Type",
    "MSource_Author",
    "MSource_Year",
    "PMID",
    "candidate_assignment",
]

grouped = {}
input_rows = 0

with INPUT.open(newline="", encoding="utf-8-sig") as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    required = {"Motif_ID", "gene_name", *EVIDENCE_FIELDS}
    missing = required - set(reader.fieldnames or [])
    if missing:
        raise ValueError(f"第 2 步结果缺少字段：{sorted(missing)}")

    for row in reader:
        input_rows += 1
        motif = row["Motif_ID"].strip()
        gene = row["gene_name"].strip()
        if not motif or not gene:
            raise ValueError(f"第 {input_rows + 1} 行 Motif_ID 或 gene_name 为空")

        key = (motif, gene)
        if key not in grouped:
            grouped[key] = {
                "values": {field: set() for field in EVIDENCE_FIELDS},
                "evidence_count": 0,
            }

        item = grouped[key]
        item["evidence_count"] += 1
        for field in EVIDENCE_FIELDS:
            value = row[field].strip()
            if value:
                item["values"][field].add(value)


unique_rows = []
for (motif, gene), item in sorted(grouped.items()):
    values = item["values"]
    statuses = values["TF_Status"]

    # 只要至少有一条 D 证据，就把该 motif–gene 组合标记为含直接证据。
    evidence_level = "D" if "D" in statuses else "I"

    output_row = {
        "Motif_ID": motif,
        "gene_name": gene,
        "evidence_level": evidence_level,
        "evidence_count": item["evidence_count"],
    }
    for field in EVIDENCE_FIELDS:
        output_row[field] = ";".join(sorted(values[field]))
    unique_rows.append(output_row)


unique_fields = [
    "Motif_ID", "gene_name", "evidence_level", "evidence_count",
    *EVIDENCE_FIELDS,
]

with OUTPUT_ALL_UNIQUE.open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=unique_fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(unique_rows)


# ============================================================
# 3. 找出全部候选 motif
# ============================================================

candidate_motifs = sorted({row["Motif_ID"] for row in unique_rows})


# ============================================================
# 4. 检查每个 motif 是否有且只有一个非空 PWM 矩阵
# ============================================================

def inspect_pwm(path):
    """检查 CIS-BP Pos/A/C/G/T 文件，返回状态、位置数和说明。"""
    lines = []
    with path.open(encoding="utf-8-sig") as handle:
        for raw in handle:
            text = raw.strip()
            if text and not text.startswith("#"):
                lines.append(re.split(r"\s+", text))

    if not lines:
        return "empty_matrix", 0, "文件没有非空内容"

    header = [value.upper() for value in lines[0]]
    if not all(base in header for base in "ACGT"):
        return "invalid_format", 0, "表头没有完整的A/C/G/T列"

    base_indices = [header.index(base) for base in "ACGT"]
    if len(lines) == 1:
        return "empty_matrix", 0, "只有表头，没有PWM数值行"

    valid_positions = 0
    for fields in lines[1:]:
        if len(fields) <= max(base_indices):
            return "invalid_format", valid_positions, "数据行列数不足"
        try:
            values = [float(fields[index]) for index in base_indices]
        except ValueError:
            return "invalid_format", valid_positions, "A/C/G/T列含非数值"
        if not all(math.isfinite(value) and value >= 0 for value in values):
            return "invalid_format", valid_positions, "A/C/G/T列含负数或非有限值"
        if sum(values) <= 0:
            return "invalid_format", valid_positions, "存在总和为0的位置"
        valid_positions += 1

    return "ok", valid_positions, ""

pwm_by_id = defaultdict(list)
all_pwm_files = []

for path in sorted(PWM_DIR.iterdir()):
    if not path.is_file():
        continue
    all_pwm_files.append(path)
    if path.suffix.lower() in {".txt", ".pwm"}:
        pwm_by_id[path.stem].append(path)


pwm_rows = []
fatal_count = 0

for motif in candidate_motifs:
    matches = pwm_by_id.get(motif, [])
    if len(matches) == 1:
        status, matrix_rows, message = inspect_pwm(matches[0])
        if status == "invalid_format":
            fatal_count += 1
    elif len(matches) == 0:
        status = "missing"
        matrix_rows = 0
        message = "没有对应PWM文件"
        fatal_count += 1
    else:
        status = "multiple"
        matrix_rows = 0
        message = "同一个motif对应多个PWM文件"
        fatal_count += 1

    pwm_rows.append({
        "Motif_ID": motif,
        "pwm_status": status,
        "pwm_count": len(matches),
        "matrix_rows": matrix_rows,
        "message": message,
        "pwm_files": ";".join(str(path) for path in matches),
    })


with OUTPUT_PWM.open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(
        handle,
        fieldnames=[
            "Motif_ID", "pwm_status", "pwm_count", "matrix_rows",
            "message", "pwm_files",
        ],
        delimiter="\t",
    )
    writer.writeheader()
    writer.writerows(pwm_rows)


# ============================================================
# 5. 排除空矩阵，输出 Step 04 可使用的关系和列表
# ============================================================

status_by_motif = {row["Motif_ID"]: row["pwm_status"] for row in pwm_rows}
usable_motifs = {
    motif for motif, status in status_by_motif.items() if status == "ok"
}
empty_motifs = {
    motif for motif, status in status_by_motif.items() if status == "empty_matrix"
}

usable_rows = [row for row in unique_rows if row["Motif_ID"] in usable_motifs]
used_tfs = sorted({row["gene_name"] for row in usable_rows})

with OUTPUT_UNIQUE.open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=unique_fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(usable_rows)

OUTPUT_MOTIFS.write_text(
    "\n".join(sorted(usable_motifs)) + "\n", encoding="utf-8"
)
OUTPUT_TFS.write_text("\n".join(used_tfs) + "\n", encoding="utf-8")

excluded_rows = []
for motif in sorted(empty_motifs):
    affected = [row for row in unique_rows if row["Motif_ID"] == motif]
    excluded_rows.append({
        "Motif_ID": motif,
        "reason": "empty_matrix",
        "affected_relationships": len(affected),
        "affected_TFs": ";".join(sorted({row["gene_name"] for row in affected})),
        "pwm_file": next(
            row["pwm_files"] for row in pwm_rows if row["Motif_ID"] == motif
        ),
    })

with OUTPUT_EXCLUDED.open("w", newline="", encoding="utf-8") as handle:
    fields = [
        "Motif_ID", "reason", "affected_relationships", "affected_TFs",
        "pwm_file",
    ]
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(excluded_rows)


# ============================================================
# 6. 输出摘要；缺失、多文件或未知格式时停止
# ============================================================

all_pwm_ids = set(pwm_by_id)
unused_pwm_ids = all_pwm_ids - set(candidate_motifs)
duplicate_rows_removed = input_rows - len(unique_rows)

summary_lines = [
    f"第 2 步输入关系：{input_rows}",
    f"唯一 motif–MSU7 locus 组合：{len(unique_rows)}",
    f"合并的重复关系：{duplicate_rows_removed}",
    f"候选 motif：{len(candidate_motifs)}",
    f"有效 PWM motif：{len(usable_motifs)}",
    f"自动排除的空 PWM motif：{len(empty_motifs)}",
    f"Step 04 可用 motif–TF 关系：{len(usable_rows)}",
    f"Step 04 可用 MSU7 TF：{len(used_tfs)}",
    f"PWM 目录文件数：{len(all_pwm_files)}",
    f"具有唯一 PWM 的使用中 motif：{sum(row['pwm_status'] == 'ok' for row in pwm_rows)}",
    f"必须人工处理的 PWM 问题：{fatal_count}",
    f"本次未使用的 PWM motif ID：{len(unused_pwm_ids)}",
    f"全部唯一关系表：{OUTPUT_ALL_UNIQUE}",
    f"Step 04 可用关系表：{OUTPUT_UNIQUE}",
    f"motif 列表：{OUTPUT_MOTIFS}",
    f"TF 列表：{OUTPUT_TFS}",
    f"PWM 检查表：{OUTPUT_PWM}",
    f"排除 motif 表：{OUTPUT_EXCLUDED}",
]

OUTPUT_SUMMARY.write_text("\n".join(summary_lines) + "\n", encoding="utf-8")
print("\n".join(summary_lines))
print(f"统计摘要：{OUTPUT_SUMMARY}")

if fatal_count:
    raise RuntimeError(
        f"有 {fatal_count} 个 motif 的 PWM 缺失、不唯一或格式未知；"
        f"请先检查 {OUTPUT_PWM}。仅表头的空矩阵已单独记录，不计入此错误。"
    )
