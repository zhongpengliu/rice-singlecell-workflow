#!/usr/bin/env python3

import csv
import glob
import os
import sys

# ============================================================
# Step 11.1：检查 22 个 Cell Ranger ARC 结果
# ============================================================

ROOT = os.path.expanduser("~/rice_singlecell_atlas")

LIB_DIR = os.path.join(
    ROOT,
    "metadata/cellranger_libraries"
)

RESULT_DIR = os.path.join(
    ROOT,
    "results/cellranger_arc"
)


# ------------------------------------------------------------
# 1. 获取 22 个样本
# ------------------------------------------------------------

samples = sorted(
    os.path.basename(x).replace(".csv", "")
    for x in glob.glob(os.path.join(LIB_DIR, "*.csv"))
)

print("预期样本数 =", len(samples))
print()


# ------------------------------------------------------------
# 2. 每个样本必须存在的关键结果
# ------------------------------------------------------------

required_files = [
    "summary.csv",
    "web_summary.html",

    "filtered_feature_bc_matrix.h5",
    "raw_feature_bc_matrix.h5",

    "gex_molecule_info.h5",

    "atac_fragments.tsv.gz",
    "atac_fragments.tsv.gz.tbi",
    "atac_peaks.bed",

    "gex_possorted_bam.bam",
    "gex_possorted_bam.bam.bai",

    "atac_possorted_bam.bam",
    "atac_possorted_bam.bam.bai",
]


# ------------------------------------------------------------
# 3. 检查每个样本
# ------------------------------------------------------------

passed = []
failed = []

print(
    f"{'Sample':25s}"
    f"{'Cells':>10s}"
    f"{'GEX_bc':>10s}"
    f"{'GEX_map':>10s}"
    f"{'ATAC_bc':>10s}"
    f"{'ATAC_map':>10s}"
)

print("-" * 75)

for sample in samples:

    outs = os.path.join(
        RESULT_DIR,
        sample,
        "outs"
    )

    problems = []

    # 3.1 检查关键文件
    for name in required_files:

        path = os.path.join(outs, name)

        if not os.path.isfile(path):
            problems.append(f"缺失:{name}")

        elif os.path.getsize(path) == 0:
            problems.append(f"空文件:{name}")


    # 3.2 读取 summary.csv
    summary = os.path.join(
        outs,
        "summary.csv"
    )

    metrics = {}

    if os.path.isfile(summary):

        try:
            with open(summary, newline="") as f:

                r = csv.reader(f)

                header = next(r)
                values = next(r)

                metrics = dict(zip(header, values))

        except Exception as e:
            problems.append(
                f"summary读取失败:{e}"
            )


    # 3.3 核心指标
    def number(name):

        try:
            return float(metrics[name])

        except:
            return None


    cells = number(
        "Estimated number of cells"
    )

    gex_bc = number(
        "GEX Valid barcodes"
    )

    gex_map = number(
        "GEX Reads mapped confidently to genome"
    )

    atac_bc = number(
        "ATAC Valid barcodes"
    )

    atac_map = number(
        "ATAC Confidently mapped read pairs"
    )


    # 3.4 最基本合理性检查
    for name, value in [
        ("cells", cells),
        ("GEX barcode", gex_bc),
        ("GEX mapping", gex_map),
        ("ATAC barcode", atac_bc),
        ("ATAC mapping", atac_map),
    ]:

        if value is None:
            problems.append(
                f"{name}缺失"
            )

        elif value <= 0:
            problems.append(
                f"{name}=0"
            )


    # 3.5 打印核心指标
    print(
        f"{sample:25s}"
        f"{int(cells) if cells else 0:10d}"
        f"{gex_bc if gex_bc is not None else 0:10.3f}"
        f"{gex_map if gex_map is not None else 0:10.3f}"
        f"{atac_bc if atac_bc is not None else 0:10.3f}"
        f"{atac_map if atac_map is not None else 0:10.3f}"
    )


    if problems:

        failed.append(
            (sample, problems)
        )

    else:

        passed.append(sample)


# ------------------------------------------------------------
# 4. 最终结果
# ------------------------------------------------------------

print()
print("========================================")
print("Cell Ranger ARC 结果检查")
print("========================================")

print("预期样本 :", len(samples))
print("通过样本 :", len(passed))
print("异常样本 :", len(failed))


if failed:

    print()
    print("异常信息：")

    for sample, problems in failed:

        print(
            sample,
            " | ",
            "; ".join(problems)
        )

    sys.exit(1)


if len(passed) == 22:

    print()
    print("[OK] 22 / 22 样本结果完整")

else:

    print()
    print("[ERROR] 样本数量不是22")

    sys.exit(1)

