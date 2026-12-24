#!/usr/bin/env python3

import argparse
import csv
import os
import re
import tempfile
from collections import defaultdict

# ============================================================
# Step 9：生成 Cell Ranger ARC libraries.csv
#
# 输入：Step7 的七列 manifest、Step8 的 FASTQ 和 .done。
# 输出：metadata/cellranger_libraries/样本名.csv。
# 每个样本一个 CSV，每个 SRR 一行，GEX、ATAC 均可有多个 SRR。
# 全部检查通过后才写出；不提前删除旧 CSV。
# ============================================================

# ------------------------------------------------------------
# 9.1 路径
# ------------------------------------------------------------

parser = argparse.ArgumentParser(description="为22个水稻Multiome样本生成ARC文库CSV")
parser.add_argument("--root", default="~/rice_singlecell_atlas", help="Linux项目根目录")
args = parser.parse_args()

ROOT = os.path.abspath(os.path.expanduser(args.root))
MANIFEST = os.path.join(ROOT, "metadata", "Multiome_SRR_manifest.tsv")
FASTQ_ROOT = os.path.join(ROOT, "fastq")
OUT_DIR = os.path.join(ROOT, "metadata", "cellranger_libraries")

# ------------------------------------------------------------
# 9.2 检查输入清单格式，不清理旧文件
# ------------------------------------------------------------

if not os.path.isfile(MANIFEST):
    raise RuntimeError(f"manifest不存在：{MANIFEST}")

manifest_columns = [
    "Sample_ID", "Tissue", "Treatment", "Stage", "Modality", "GSM", "SRR"
]
samples = defaultdict(list)
seen_srr = set()
gsm_owners = {}
n_gex = 0
n_atac = 0

# ------------------------------------------------------------
# 9.3 读取 manifest，建立每个样本的 SRR 列表
# ------------------------------------------------------------

with open(MANIFEST, encoding="utf-8", newline="") as f:
    reader = csv.DictReader(f, delimiter="\t")

    if reader.fieldnames != manifest_columns:
        raise RuntimeError("manifest表头必须与Step7的七列输出一致")

    for x in reader:
        if None in x or any(value is None for value in x.values()):
            raise RuntimeError(f"manifest第{reader.line_num}行不是七列")

        sample = x["Sample_ID"]
        modality = x["Modality"]
        gsm = x["GSM"]
        srr = x["SRR"]

        if not re.fullmatch(r"[A-Za-z0-9_]+_Rep[12]", sample):
            raise RuntimeError(f"非法Sample_ID：{sample!r}")
        if modality not in {"GEX", "ATAC"}:
            raise RuntimeError(f"{srr}: 未知Modality = {modality!r}")
        if not re.fullmatch(r"GSM[0-9]+", gsm) or not re.fullmatch(r"SRR[0-9]+", srr):
            raise RuntimeError(f"manifest第{reader.line_num}行的GSM/SRR不合法")

        if srr in seen_srr:
            raise RuntimeError(f"manifest存在重复SRR：{srr}")
        seen_srr.add(srr)

        # 同一GSM可有多个SRR，但只能属于同一样本、同一模态。
        owner = (sample, modality)
        if gsm in gsm_owners and gsm_owners[gsm] != owner:
            raise RuntimeError(f"{gsm}: 被不同样本或模态重复使用")
        gsm_owners[gsm] = owner

        fastq_dir = os.path.join(FASTQ_ROOT, sample, modality, srr)
        samples[sample].append({
            "modality": modality,
            "gsm": gsm,
            "srr": srr,
            "fastq_dir": fastq_dir
        })

        if modality == "GEX":
            n_gex += 1
        else:
            n_atac += 1

# ------------------------------------------------------------
# 9.4 检查本项目的样本和 SRR 数量
# ------------------------------------------------------------

n_total = len(seen_srr)
if (n_total, n_gex, n_atac, len(samples)) != (129, 31, 98, 22):
    raise RuntimeError(
        f"数量异常：SRR={n_total}、GEX={n_gex}、ATAC={n_atac}、样本={len(samples)}；"
        "本项目预期为129、31、98、22"
    )

# ------------------------------------------------------------
# 9.5 检查文库配对、完成标记和 FASTQ
# ------------------------------------------------------------

for sample, rows in samples.items():
    for modality in ("GEX", "ATAC"):
        gsms = {x["gsm"] for x in rows if x["modality"] == modality}
        if len(gsms) != 1:
            raise RuntimeError(f"{sample}: {modality}必须且只能对应一个GSM，实际{len(gsms)}个")

    for x in rows:
        fastq_dir = x["fastq_dir"]
        srr = x["srr"]
        modality = x["modality"]

        if not os.path.isdir(fastq_dir):
            raise RuntimeError(f"{srr}: FASTQ目录不存在：{fastq_dir}")

        done = os.path.join(fastq_dir, ".done")
        if not os.path.isfile(done):
            raise RuntimeError(f"{srr}: Step8未完成，没有.done")

        # 兼容旧版空.done；新版非空标记还要核对归属。
        with open(done, encoding="utf-8") as f:
            done_content = f.read().strip()
        if done_content and done_content.split("\t") != [sample, modality, x["gsm"], srr]:
            raise RuntimeError(f"{srr}: .done内容与manifest归属不一致")

        read_types = ["R1", "R2"]
        if modality == "ATAC":
            read_types += ["I1", "I2"]

        expected = {
            os.path.join(fastq_dir, f"{sample}_S1_L001_{read}_001.fastq.gz")
            for read in read_types
        }

        for fq in sorted(expected):
            if not os.path.isfile(fq) or os.path.getsize(fq) == 0:
                raise RuntimeError(f"{srr}: FASTQ缺失或为空：{fq}")

        # ARC会扫描子目录，因此也排除藏在子目录中的额外FASTQ。
        actual = {
            os.path.join(directory, name)
            for directory, _, names in os.walk(fastq_dir)
            for name in names if name.endswith(".fastq.gz")
        }
        extra = sorted(actual - expected)
        if extra:
            raise RuntimeError(f"{srr}: 存在预期以外的FASTQ，请移出后重跑：{extra}")

# 避免下游按*.csv读取时误用旧样本；发现多余CSV先停止，不自动删除。
expected_csv = {f"{sample}.csv" for sample in samples}
if os.path.exists(OUT_DIR):
    if not os.path.isdir(OUT_DIR):
        raise RuntimeError(f"输出路径不是目录：{OUT_DIR}")
    existing_csv = {name for name in os.listdir(OUT_DIR) if name.endswith(".csv")}
    extra_csv = sorted(existing_csv - expected_csv)
    if extra_csv:
        raise RuntimeError(f"输出目录有本次清单以外的CSV，请移出后重跑：{extra_csv}")
    for name in existing_csv:
        if not os.path.isfile(os.path.join(OUT_DIR, name)):
            raise RuntimeError(f"CSV输出路径不是普通文件：{name}")

# ------------------------------------------------------------
# 9.6 全部检查通过后，每个样本写一个 libraries.csv
# ------------------------------------------------------------

os.makedirs(OUT_DIR, exist_ok=True)

for sample in sorted(samples):
    outfile = os.path.join(OUT_DIR, f"{sample}.csv")
    rows = sorted(
        samples[sample],
        key=lambda x: (0 if x["modality"] == "GEX" else 1, x["srr"])
    )

    # 单个CSV先写临时文件，再替换正式文件，避免写到一半留下残缺CSV。
    temporary_path = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w", encoding="utf-8", newline="", dir=OUT_DIR,
            prefix=f"{sample}.", suffix=".tmp", delete=False
        ) as out:
            temporary_path = out.name
            writer = csv.writer(out)
            writer.writerow(["fastqs", "sample", "library_type"])

            for x in rows:
                library_type = (
                    "Gene Expression" if x["modality"] == "GEX"
                    else "Chromatin Accessibility"
                )
                writer.writerow([x["fastq_dir"], sample, library_type])

        os.replace(temporary_path, outfile)
    finally:
        if temporary_path is not None and os.path.exists(temporary_path):
            os.remove(temporary_path)

    print(f"[WRITE] {sample}.csv：GEX/ATAC共{len(rows)}个SRR")

# ------------------------------------------------------------
# 9.7 检查输出文件并汇总
# ------------------------------------------------------------

for name in expected_csv:
    path = os.path.join(OUT_DIR, name)
    if not os.path.isfile(path) or os.path.getsize(path) == 0:
        raise RuntimeError(f"CSV输出缺失或为空：{path}")

print(f"[SUMMARY] 样本={len(samples)} | SRR={n_total} | GEX={n_gex} | ATAC={n_atac}")
print(f"[OK] 22个libraries.csv全部生成：{OUT_DIR}")
