#!/usr/bin/env python3

import csv
import os
from collections import defaultdict

# ============================================================
# Step 9：生成 Cell Ranger ARC libraries.csv
#
# 输入：
#   metadata/Multiome_SRR_manifest.tsv
#   fastq/
#
# 输出：
#   metadata/cellranger_libraries/*.csv
#
# 原则：
#   1. 每个 Multiome 样本生成 1 个 CSV
#   2. 每个 SRR 对应 1 行
#   3. GEX / ATAC 可以分别包含多个 SRR
#   4. 只接受 Step 8 已完成（.done）的 SRR
# ============================================================


# ------------------------------------------------------------
# 9.1 路径
# ------------------------------------------------------------

ROOT = os.path.expanduser("~/rice_singlecell_atlas")

MANIFEST = os.path.join(
    ROOT,
    "metadata/Multiome_SRR_manifest.tsv"
)

FASTQ_ROOT = os.path.join(
    ROOT,
    "fastq"
)

OUT_DIR = os.path.join(
    ROOT,
    "metadata/cellranger_libraries"
)

os.makedirs(OUT_DIR, exist_ok=True)


# ------------------------------------------------------------
# 9.2 清理旧的 libraries.csv
# ------------------------------------------------------------

for name in os.listdir(OUT_DIR):
    if name.endswith(".csv"):
        os.remove(os.path.join(OUT_DIR, name))


# ------------------------------------------------------------
# 9.3 读取 manifest
# ------------------------------------------------------------

samples = defaultdict(list)

n_total = 0
n_gex = 0
n_atac = 0

with open(MANIFEST, newline="") as f:

    reader = csv.DictReader(f, delimiter="\t")

    for x in reader:

        sample = x["Sample_ID"]
        modality = x["Modality"]
        gsm = x["GSM"]
        srr = x["SRR"]

        if modality not in {"GEX", "ATAC"}:
            raise RuntimeError(
                f"{srr}: 未知 Modality = {modality}"
            )

        fastq_dir = os.path.join(
            FASTQ_ROOT,
            sample,
            modality,
            srr
        )

        samples[sample].append({
            "modality": modality,
            "gsm": gsm,
            "srr": srr,
            "fastq_dir": fastq_dir
        })

        n_total += 1

        if modality == "GEX":
            n_gex += 1
        else:
            n_atac += 1


# ------------------------------------------------------------
# 9.4 检查 manifest 总体数量
# ------------------------------------------------------------

if n_total != 129:
    raise RuntimeError(
        f"SRR总数异常：{n_total}，预期129"
    )

if n_gex != 31:
    raise RuntimeError(
        f"GEX SRR数异常：{n_gex}，预期31"
    )

if n_atac != 98:
    raise RuntimeError(
        f"ATAC SRR数异常：{n_atac}，预期98"
    )

if len(samples) != 22:
    raise RuntimeError(
        f"Multiome样本数异常：{len(samples)}，预期22"
    )


# ------------------------------------------------------------
# 9.5 严格检查每个 SRR
# ------------------------------------------------------------

for sample, rows in samples.items():

    # 1. 每个样本必须只有1个GEX GSM
    gex_gsm = {
        x["gsm"]
        for x in rows
        if x["modality"] == "GEX"
    }

    # 2. 每个样本必须只有1个ATAC GSM
    atac_gsm = {
        x["gsm"]
        for x in rows
        if x["modality"] == "ATAC"
    }

    if len(gex_gsm) != 1:
        raise RuntimeError(
            f"{sample}: GEX GSM数量异常 = {len(gex_gsm)}"
        )

    if len(atac_gsm) != 1:
        raise RuntimeError(
            f"{sample}: ATAC GSM数量异常 = {len(atac_gsm)}"
        )


    # 3. 检查每个SRR
    for x in rows:

        fastq_dir = x["fastq_dir"]
        srr = x["srr"]
        modality = x["modality"]

        if not os.path.isdir(fastq_dir):
            raise RuntimeError(
                f"{srr}: FASTQ目录不存在：{fastq_dir}"
            )

        # Step 8必须成功完成
        done = os.path.join(
            fastq_dir,
            ".done"
        )

        if not os.path.isfile(done):
            raise RuntimeError(
                f"{srr}: Step 8未完成，没有.done"
            )


        # 文件前缀
        prefix = os.path.join(
            fastq_dir,
            f"{sample}_S1_L001"
        )


        # GEX：R1 + R2
        if modality == "GEX":

            expected = [
                prefix + "_R1_001.fastq.gz",
                prefix + "_R2_001.fastq.gz"
            ]


        # ATAC：R1 + R2 + I1 + I2
        else:

            expected = [
                prefix + "_R1_001.fastq.gz",
                prefix + "_R2_001.fastq.gz",
                prefix + "_I1_001.fastq.gz",
                prefix + "_I2_001.fastq.gz"
            ]


        # 检查文件存在且非空
        for fq in expected:

            if not os.path.isfile(fq):
                raise RuntimeError(
                    f"{srr}: FASTQ缺失：{fq}"
                )

            if os.path.getsize(fq) == 0:
                raise RuntimeError(
                    f"{srr}: FASTQ为空：{fq}"
                )


# ------------------------------------------------------------
# 9.6 生成每个样本的 libraries.csv
# ------------------------------------------------------------

for sample in sorted(samples):

    outfile = os.path.join(
        OUT_DIR,
        f"{sample}.csv"
    )

    with open(outfile, "w", newline="") as out:

        writer = csv.writer(out)

        writer.writerow([
            "fastqs",
            "sample",
            "library_type"
        ])

        # 固定顺序：GEX → ATAC → SRR
        rows = sorted(
            samples[sample],
            key=lambda x: (
                0 if x["modality"] == "GEX" else 1,
                x["srr"]
            )
        )

        for x in rows:

            if x["modality"] == "GEX":
                library_type = "Gene Expression"
            else:
                library_type = "Chromatin Accessibility"

            writer.writerow([
                x["fastq_dir"],
                sample,
                library_type
            ])


# ------------------------------------------------------------
# 9.7 最终检查
# ------------------------------------------------------------

csv_files = [
    x
    for x in os.listdir(OUT_DIR)
    if x.endswith(".csv")
]

print("========================================")
print("Step 9")
print("========================================")
print("Multiome样本数 :", len(samples))
print("SRR总数        :", n_total)
print("GEX SRR数      :", n_gex)
print("ATAC SRR数     :", n_atac)
print("libraries.csv数:", len(csv_files))

if len(csv_files) != 22:
    raise RuntimeError(
        f"libraries.csv数量异常：{len(csv_files)}"
    )

print("[OK] 22个 libraries.csv 全部生成")
