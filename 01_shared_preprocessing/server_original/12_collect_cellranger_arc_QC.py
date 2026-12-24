#!/usr/bin/env python3

import csv
import glob
import os

# ============================================================
# Step 12：汇总 22 个 Cell Ranger ARC 样本 QC
# ============================================================

ROOT = os.path.expanduser("~/rice_singlecell_atlas")

IN_PATTERN = os.path.join(
    ROOT,
    "results/cellranger_arc/*/outs/summary.csv"
)

OUT = os.path.join(
    ROOT,
    "metadata/cellranger_arc_QC.tsv"
)

# ------------------------------------------------------------
# 1. 读取所有 summary.csv
# ------------------------------------------------------------

rows = []

for file in sorted(glob.glob(IN_PATTERN)):

    sample = file.split(os.sep)[-3]

    with open(file, newline="") as f:
        reader = csv.reader(f)

        header = next(reader)
        values = next(reader)

    row = dict(zip(header, values))
    row["Sample"] = sample

    rows.append(row)

# ------------------------------------------------------------
# 2. 检查样本数量
# ------------------------------------------------------------

print("检测到样本数 =", len(rows))

if len(rows) != 22:
    raise RuntimeError(
        f"Cell Ranger ARC 完成样本数异常：{len(rows)}，预期22"
    )

# ------------------------------------------------------------
# 3. 输出 QC 总表
# ------------------------------------------------------------

fields = ["Sample"]

for row in rows:
    for key in row:
        if key != "Sample" and key not in fields:
            fields.append(key)

with open(OUT, "w", newline="") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(rows)

# ------------------------------------------------------------
# 4. 完成
# ------------------------------------------------------------

print("[OK] QC汇总完成")
print("输出 =", OUT)

