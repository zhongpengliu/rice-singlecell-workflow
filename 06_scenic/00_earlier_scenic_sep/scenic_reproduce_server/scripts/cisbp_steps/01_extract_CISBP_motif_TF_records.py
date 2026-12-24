#!/usr/bin/env python3
"""
CIS-BP 3.10 整理第 1 步：提取“有 motif 的 TF–motif 记录”。

意义：
    CIS-BP 原始表很大，混有直接 motif、推断 motif 和没有 motif 的 TF。
    本脚本先生成一张较小、容易查看的关系表，为下一步转换 MSU7 ID 做准备。

输入：
    original/TF_Information_all_motifs_plus.txt

输出：
    work/01_motif_TF_records.tsv
        只保留 TF_Status 为 D 或 I、且 Motif_ID 有效的记录。

    work/01_summary.txt
        记录保留行数、CIS-BP TF_ID 数、motif 数以及 D/I 数量。

本步骤不会：
    1. 修改 original 中的任何文件；
    2. 转换 MSU7 基因 ID；
    3. 读取 pwms_all_motifs/；
    4. 生成 .cb、motifs_list.txt 或 annotations.tbl。
"""

import csv
from collections import Counter
from pathlib import Path


# ============================================================
# 1. 输入和输出路径
# ============================================================

ROOT = Path(
    "/public/home/liuzhongpeng/rice_singlecell_atlas/"
    "scenic_reproduce/reference/CISBP_3.10_rice"
)

INPUT = ROOT / "original/TF_Information_all_motifs_plus.txt"
WORK = ROOT / "work"
OUTPUT_TABLE = WORK / "01_motif_TF_records.tsv"
OUTPUT_SUMMARY = WORK / "01_summary.txt"


# ============================================================
# 2. 读取表头，明确需要保留的列
# ============================================================

if not INPUT.is_file():
    raise FileNotFoundError(f"找不到输入文件：{INPUT}")

WORK.mkdir(parents=True, exist_ok=True)

with INPUT.open(newline="", encoding="utf-8-sig") as handle:
    reader = csv.reader(handle, delimiter="\t")
    header = next(reader)

    # CIS-BP 表中有两个同名 DBID：
    # 第一个 DBID 是 TF 基因 ID，例如 LOC_Os08g36920；
    # 第二个 DBID 是 motif 来源 ID，例如 pTH7225。
    dbid_positions = [i for i, name in enumerate(header) if name == "DBID"]
    if len(dbid_positions) != 2:
        raise ValueError(f"预期有两个 DBID 列，实际为 {len(dbid_positions)} 个")

    # 输出列名 : 原始表中的列位置
    keep = {
        "TF_ID": header.index("TF_ID"),
        "Motif_ID": header.index("Motif_ID"),
        "TF_DBID": dbid_positions[0],
        "TF_Name": header.index("TF_Name"),
        "TF_Species": header.index("TF_Species"),
        "TF_Status": header.index("TF_Status"),
        "Family_Name": header.index("Family_Name"),
        "Motif_DBID": dbid_positions[1],
        "Motif_Type": header.index("Motif_Type"),
        "MSource_Identifier": header.index("MSource_Identifier"),
        "MSource_Type": header.index("MSource_Type"),
        "MSource_Author": header.index("MSource_Author"),
        "MSource_Year": header.index("MSource_Year"),
        "PMID": header.index("PMID"),
    }

    # ========================================================
    # 3. 只保留具有直接或推断 motif 的记录
    # ========================================================

    records = []
    skipped = 0

    for line_number, fields in enumerate(reader, start=2):
        if not fields or all(not value.strip() for value in fields):
            continue

        if len(fields) != len(header):
            raise ValueError(
                f"第 {line_number} 行的列数为 {len(fields)}，"
                f"但表头有 {len(header)} 列；请检查原始 TSV 文件"
            )

        motif_id = fields[keep["Motif_ID"]].strip()
        status = fields[keep["TF_Status"]].strip()

        # D = 直接 motif；I = 推断 motif；N = 没有 motif。
        if status not in {"D", "I"} or motif_id in {"", ".", "NULL"}:
            skipped += 1
            continue

        records.append({
            output_name: fields[input_position].strip()
            for output_name, input_position in keep.items()
        })


# ============================================================
# 4. 输出简化关系表和统计摘要
# ============================================================

with OUTPUT_TABLE.open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(keep), delimiter="\t")
    writer.writeheader()
    writer.writerows(records)

status_count = Counter(row["TF_Status"] for row in records)
all_tfs = {row["TF_ID"] for row in records}
all_motifs = {row["Motif_ID"] for row in records}
all_pairs = {(row["TF_ID"], row["Motif_ID"]) for row in records}
direct_tfs = {row["TF_ID"] for row in records if row["TF_Status"] == "D"}
inferred_tfs = {row["TF_ID"] for row in records if row["TF_Status"] == "I"}

summary_lines = [
    f"输入文件：{INPUT}",
    f"输出表格：{OUTPUT_TABLE}",
    f"保留的 TF–motif 记录：{len(records)}",
    f"跳过的 N / 无 motif 记录：{skipped}",
    f"不同 CIS-BP TF_ID：{len(all_tfs)}",
    f"不同 motif：{len(all_motifs)}",
    f"不同 TF_ID–Motif_ID 组合：{len(all_pairs)}",
    f"重复的 TF_ID–Motif_ID 记录：{len(records) - len(all_pairs)}",
    f"D 直接证据记录：{status_count['D']}",
    f"D 直接证据 CIS-BP TF_ID：{len(direct_tfs)}",
    f"I 推断证据记录：{status_count['I']}",
    f"I 推断证据 CIS-BP TF_ID：{len(inferred_tfs)}",
]

OUTPUT_SUMMARY.write_text("\n".join(summary_lines) + "\n", encoding="utf-8")

print("\n".join(summary_lines))
print(f"统计摘要：{OUTPUT_SUMMARY}")
