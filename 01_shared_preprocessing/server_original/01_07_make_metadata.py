#!/usr/bin/env python3

import csv
import gzip
import os
import re
from collections import defaultdict

# ============================================================
# Step 1–7：构建 Rice Multiome metadata
#
# 输入：
#   SraRunTable.csv
#   metadata/GSE232863_family.soft.gz
#
# 输出：
#   1. SRR_to_GSM.tsv
#   2. GSM_to_SRR.tsv
#   3. GSM_title.tsv
#   4. GSM_pair_map.tsv
#   5. Multiome_samples.tsv
#   6. Multiome_SRR_manifest.tsv
# ============================================================


# ------------------------------------------------------------
# 1. 参数
# ------------------------------------------------------------

ROOT = os.path.expanduser("~/rice_singlecell_atlas")
META = os.path.join(ROOT, "metadata")

SRA_TABLE = os.path.join(ROOT, "SraRunTable.csv")
SOFT = os.path.join(META, "GSE232863_family.soft.gz")

os.makedirs(META, exist_ok=True)


def na(x):
    """空值统一写成NA。"""
    x = x.strip()
    return x if x else "NA"


def srr_key(x):
    return int(x.replace("SRR", ""))


def write_tsv(path, header, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(
            f,
            delimiter="\t",
            lineterminator="\n"
        )
        w.writerow(header)
        w.writerows(rows)


# ------------------------------------------------------------
# 2. 读取 SraRunTable
#
# 关系：
#   SRR → SRX
# ------------------------------------------------------------

with open(
    SRA_TABLE,
    newline="",
    encoding="utf-8-sig"
) as f:

    reader = csv.DictReader(f)
    sra_rows = list(reader)
    header = reader.fieldnames


required = [
    "Run",
    "Experiment",
    "Assay Type",
    "tissue",
    "treatment",
    "stage"
]

for col in required:
    if col not in header:
        raise RuntimeError(
            f"SraRunTable缺少列：{col}"
        )


all_srr = [
    row["Run"].strip()
    for row in sra_rows
]

all_srx = {
    row["Experiment"].strip()
    for row in sra_rows
}


if len(all_srr) != 129:
    raise RuntimeError(
        f"SRR数量异常：{len(all_srr)}"
    )

if len(set(all_srr)) != 129:
    raise RuntimeError(
        "存在重复SRR"
    )

print("[1] SraRunTable")
print("    SRR =", len(all_srr))


# ------------------------------------------------------------
# 3. 解析 GEO SOFT
#
# 获取：
#   GSM → Title
#   SRX → GSM
# ------------------------------------------------------------

gsm_title = {}
gsm_srx = defaultdict(set)

current_gsm = None


with gzip.open(
    SOFT,
    "rt",
    encoding="utf-8",
    errors="replace"
) as f:

    for line in f:

        line = line.rstrip("\n")


        # 新的GSM区块
        if line.startswith("^SAMPLE = "):

            current_gsm = (
                line.split("=", 1)[1].strip()
            )

            continue


        # 离开GSM区块
        if line.startswith("^"):

            current_gsm = None
            continue


        if current_gsm is None:
            continue


        # Sample title
        if line.startswith("!Sample_title = "):

            gsm_title[current_gsm] = (
                line.split("=", 1)[1].strip()
            )


        # 提取SRX
        for srx in re.findall(r"SRX\d+", line):

            if srx in all_srx:
                gsm_srx[current_gsm].add(srx)


# ------------------------------------------------------------
# 3.1 建立 SRX → GSM
# ------------------------------------------------------------

srx_to_gsm = {}

for gsm, srxs in gsm_srx.items():

    for srx in srxs:

        if (
            srx in srx_to_gsm
            and srx_to_gsm[srx] != gsm
        ):
            raise RuntimeError(
                f"{srx} 对应多个GSM"
            )

        srx_to_gsm[srx] = gsm


missing_srx = sorted(
    all_srx - set(srx_to_gsm)
)

if missing_srx:
    raise RuntimeError(
        "以下SRX在GEO中找不到GSM：\n"
        + "\n".join(missing_srx)
    )


project_gsms = set(srx_to_gsm.values())

if len(project_gsms) != 44:
    raise RuntimeError(
        f"GSM数量异常：{len(project_gsms)}"
    )


print("[2] GEO SOFT")
print("    GSM =", len(project_gsms))


# ------------------------------------------------------------
# 4. SRR → SRX → GSM
# ------------------------------------------------------------

srr_to_gsm = []
srr_gsm = {}

for row in sra_rows:

    srr = row["Run"].strip()
    srx = row["Experiment"].strip()
    gsm = srx_to_gsm[srx]

    srr_gsm[srr] = gsm

    srr_to_gsm.append([
        srr,
        srx,
        gsm
    ])


write_tsv(
    os.path.join(META, "SRR_to_GSM.tsv"),
    ["SRR", "SRX", "GSM"],
    srr_to_gsm
)

print("[3] SRR_to_GSM.tsv")
print("    SRR =", len(srr_to_gsm))


# ------------------------------------------------------------
# 5. GSM → SRRs
# ------------------------------------------------------------

gsm_data = {}


def assay_modality(assay):

    a = assay.lower()

    if "atac" in a:
        return "ATAC"

    if "rna" in a:
        return "GEX"

    raise RuntimeError(
        f"无法识别Assay Type：{assay}"
    )


for row in sra_rows:

    srr = row["Run"].strip()
    gsm = srr_gsm[srr]

    assay = row["Assay Type"].strip()
    modality = assay_modality(assay)

    tissue = row["tissue"].strip()
    treatment = row["treatment"].strip()
    stage = row["stage"].strip()


    if gsm not in gsm_data:

        gsm_data[gsm] = {
            "Assay": assay,
            "Modality": modality,
            "Tissue": tissue,
            "Treatment": treatment,
            "Stage": stage,
            "SRRs": []
        }


    # 同一个GSM的metadata必须一致
    d = gsm_data[gsm]

    for key, value in [
        ("Assay", assay),
        ("Modality", modality),
        ("Tissue", tissue),
        ("Treatment", treatment),
        ("Stage", stage)
    ]:

        if d[key] != value:

            raise RuntimeError(
                f"{gsm} 的 {key} 不一致"
            )


    d["SRRs"].append(srr)


n_gex_gsm = sum(
    d["Modality"] == "GEX"
    for d in gsm_data.values()
)

n_atac_gsm = sum(
    d["Modality"] == "ATAC"
    for d in gsm_data.values()
)


if (
    len(gsm_data) != 44
    or n_gex_gsm != 22
    or n_atac_gsm != 22
):
    raise RuntimeError(
        f"GSM分类异常："
        f"总数={len(gsm_data)}, "
        f"GEX={n_gex_gsm}, "
        f"ATAC={n_atac_gsm}"
    )


gsm_to_srr_rows = []

for gsm in sorted(gsm_data):

    d = gsm_data[gsm]
    srrs = sorted(
        d["SRRs"],
        key=srr_key
    )

    gsm_to_srr_rows.append([
        gsm,
        d["Assay"],
        na(d["Tissue"]),
        na(d["Treatment"]),
        na(d["Stage"]),
        len(srrs),
        ",".join(srrs)
    ])


write_tsv(
    os.path.join(META, "GSM_to_SRR.tsv"),
    [
        "GSM",
        "Assay",
        "Tissue",
        "Treatment",
        "Stage",
        "N_SRR",
        "SRRs"
    ],
    gsm_to_srr_rows
)

print("[4] GSM_to_SRR.tsv")
print(
    f"    44 GSM = "
    f"{n_gex_gsm} GEX + {n_atac_gsm} ATAC"
)


# ------------------------------------------------------------
# 6. GSM title + GEX/ATAC配对
# ------------------------------------------------------------

missing_title = [
    gsm
    for gsm in project_gsms
    if gsm not in gsm_title
]

if missing_title:
    raise RuntimeError(
        "以下GSM缺少Sample_title：\n"
        + "\n".join(missing_title)
    )


write_tsv(
    os.path.join(META, "GSM_title.tsv"),
    ["GSM", "Title"],
    [
        [gsm, gsm_title[gsm]]
        for gsm in sorted(project_gsms)
    ]
)


pairs = defaultdict(dict)


for gsm in project_gsms:

    title = gsm_title[gsm]

    m = re.match(
        r"^Rice-sc(RNA|ATAC)-(.+)$",
        title
    )

    if not m:
        raise RuntimeError(
            f"无法解析Sample_title：{title}"
        )


    modality = (
        "GEX"
        if m.group(1) == "RNA"
        else "ATAC"
    )

    sample_id = (
        m.group(2)
        .replace("-", "_")
    )


    # GEO title与SRA assay必须一致
    if gsm_data[gsm]["Modality"] != modality:

        raise RuntimeError(
            f"{gsm} modality不一致："
            f"GEO={modality}, "
            f"SRA={gsm_data[gsm]['Modality']}"
        )


    if modality in pairs[sample_id]:

        raise RuntimeError(
            f"{sample_id} 出现重复{modality}"
        )


    pairs[sample_id][modality] = {
        "GSM": gsm,
        "Title": title
    }


for sample, p in pairs.items():

    if set(p) != {"GEX", "ATAC"}:

        raise RuntimeError(
            f"{sample} GEX/ATAC配对不完整"
        )


if len(pairs) != 22:

    raise RuntimeError(
        f"Multiome样本数异常：{len(pairs)}"
    )


pair_rows = []

for sample in sorted(pairs):

    p = pairs[sample]

    pair_rows.append([
        sample,
        p["GEX"]["GSM"],
        p["ATAC"]["GSM"],
        p["GEX"]["Title"],
        p["ATAC"]["Title"]
    ])


write_tsv(
    os.path.join(META, "GSM_pair_map.tsv"),
    [
        "Sample_ID",
        "GEX_GSM",
        "ATAC_GSM",
        "GEX_Title",
        "ATAC_Title"
    ],
    pair_rows
)

print("[5] GSM_pair_map.tsv")
print("    Multiome samples = 22")


# ------------------------------------------------------------
# 7. 生成22个Multiome样本
#
# GEX和ATAC必须：
#   Tissue一致
#   Treatment一致
#   Stage一致
# ------------------------------------------------------------

multiome = []

for sample in sorted(pairs):

    gex_gsm = pairs[sample]["GEX"]["GSM"]
    atac_gsm = pairs[sample]["ATAC"]["GSM"]

    gex = gsm_data[gex_gsm]
    atac = gsm_data[atac_gsm]


    for key in [
        "Tissue",
        "Treatment",
        "Stage"
    ]:

        if gex[key] != atac[key]:

            raise RuntimeError(
                f"{sample}: "
                f"GEX/ATAC {key} 不一致"
            )


    gex_srrs = sorted(
        gex["SRRs"],
        key=srr_key
    )

    atac_srrs = sorted(
        atac["SRRs"],
        key=srr_key
    )


    multiome.append({
        "Sample_ID": sample,
        "Tissue": na(gex["Tissue"]),
        "Treatment": na(gex["Treatment"]),
        "Stage": na(gex["Stage"]),
        "GEX_GSM": gex_gsm,
        "GEX_SRRs": gex_srrs,
        "ATAC_GSM": atac_gsm,
        "ATAC_SRRs": atac_srrs
    })


sample_rows = []

for x in multiome:

    sample_rows.append([
        x["Sample_ID"],
        x["Tissue"],
        x["Treatment"],
        x["Stage"],
        x["GEX_GSM"],
        len(x["GEX_SRRs"]),
        ",".join(x["GEX_SRRs"]),
        x["ATAC_GSM"],
        len(x["ATAC_SRRs"]),
        ",".join(x["ATAC_SRRs"])
    ])


write_tsv(
    os.path.join(
        META,
        "Multiome_samples.tsv"
    ),
    [
        "Sample_ID",
        "Tissue",
        "Treatment",
        "Stage",
        "GEX_GSM",
        "GEX_N_SRR",
        "GEX_SRRs",
        "ATAC_GSM",
        "ATAC_N_SRR",
        "ATAC_SRRs"
    ],
    sample_rows
)


# ------------------------------------------------------------
# 7.1 展开成最终129行SRR manifest
# ------------------------------------------------------------

manifest = []

for x in multiome:

    for srr in x["GEX_SRRs"]:

        manifest.append([
            x["Sample_ID"],
            x["Tissue"],
            x["Treatment"],
            x["Stage"],
            "GEX",
            x["GEX_GSM"],
            srr
        ])


    for srr in x["ATAC_SRRs"]:

        manifest.append([
            x["Sample_ID"],
            x["Tissue"],
            x["Treatment"],
            x["Stage"],
            "ATAC",
            x["ATAC_GSM"],
            srr
        ])


final_srr = [
    x[6]
    for x in manifest
]

n_gex = sum(
    x[4] == "GEX"
    for x in manifest
)

n_atac = sum(
    x[4] == "ATAC"
    for x in manifest
)


# ------------------------------------------------------------
# 7.2 最终严格检查
# ------------------------------------------------------------

if len(manifest) != 129:
    raise RuntimeError(
        f"最终SRR数异常：{len(manifest)}"
    )

if len(set(final_srr)) != 129:
    raise RuntimeError(
        "最终manifest存在重复SRR"
    )

if set(final_srr) != set(all_srr):
    raise RuntimeError(
        "最终manifest与SraRunTable的SRR不一致"
    )

if n_gex != 31 or n_atac != 98:
    raise RuntimeError(
        f"SRR modality异常："
        f"GEX={n_gex}, ATAC={n_atac}"
    )


write_tsv(
    os.path.join(
        META,
        "Multiome_SRR_manifest.tsv"
    ),
    [
        "Sample_ID",
        "Tissue",
        "Treatment",
        "Stage",
        "Modality",
        "GSM",
        "SRR"
    ],
    manifest
)


print("[6] Multiome_samples.tsv")
print("    samples = 22")

print("[7] Multiome_SRR_manifest.tsv")
print("    SRR  = 129")
print("    GEX  = 31")
print("    ATAC = 98")

print()
print("[OK] Step 1–7 全部完成")

