#!/usr/bin/env python3
"""Step 1–7：整理 GSE232863 / PRJNA974167 的 Multiome 样本对应关系。"""

import argparse
import csv
import gzip
import os
import re
from collections import defaultdict

# ============================================================
# Step 1–7：构建 Rice Multiome metadata
#
# 输入：SraRunTable.csv、metadata/GSE232863_family.soft.gz
# 输出：metadata/ 下的六个 TSV；全部检查通过以后才写入。
# 不下载测序数据，不修改 FASTQ、ARC 或已有 Seurat 结果。
# ============================================================

# ------------------------------------------------------------
# 1. 路径和本项目的预期数量
# ------------------------------------------------------------
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "--root", default="~/rice_singlecell_atlas",
    help="项目根目录，默认 ~/rice_singlecell_atlas"
)
args = parser.parse_args()
ROOT = os.path.abspath(os.path.expanduser(args.root))
META = os.path.join(ROOT, "metadata")
SRA_TABLE = os.path.join(ROOT, "SraRunTable.csv")
SOFT = os.path.join(META, "GSE232863_family.soft.gz")

# 沿用原脚本的项目检查，不适用于任意其他 GEO 数据集。
EXPECTED_SRR = 129
EXPECTED_GSM = 44
EXPECTED_SAMPLES = 22
EXPECTED_GEX_SRR = 31
EXPECTED_ATAC_SRR = 98


def na(value):
    """空字符串在输出中写成 NA，不改变已有的非空标签。"""
    value = (value or "").strip()
    return value if value else "NA"


def srr_key(srr):
    """按 SRR 后面的数字排序；编号格式已在读取时检查。"""
    return int(srr[3:])


def write_tsv(path, header, rows):
    """先写临时文件，写完以后替换同名结果，避免单个 TSV 只写了一半。"""
    temporary = path + ".tmp"
    try:
        with open(temporary, "w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(header)
            writer.writerows(rows)
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary):
            os.remove(temporary)


# ------------------------------------------------------------
# 2. 读取 SraRunTable：SRR → SRX
# 必须有表头、正确列数、有效编号；空的组织/时期标签可以保留为 NA。
# ------------------------------------------------------------
for path in (SRA_TABLE, SOFT):
    if not os.path.isfile(path):
        raise RuntimeError(f"输入文件不存在：{path}")

required = ["Run", "Experiment", "Assay Type", "tissue", "treatment", "stage"]
sra_rows = []
with open(SRA_TABLE, newline="", encoding="utf-8-sig") as handle:
    reader = csv.DictReader(handle)
    header = reader.fieldnames
    if not header:
        raise RuntimeError("SraRunTable.csv 为空，或没有表头")
    if len(header) != len(set(header)):
        raise RuntimeError("SraRunTable.csv 存在重复列名")
    missing = [column for column in required if column not in header]
    if missing:
        raise RuntimeError("SraRunTable 缺少列：" + ", ".join(missing))

    for row in reader:
        if None in row or any(value is None for value in row.values()):
            raise RuntimeError(f"CSV 第 {reader.line_num} 行的字段数与表头不一致")
        row = {column: value.strip() for column, value in row.items()}
        if not re.fullmatch(r"SRR\d+", row["Run"]):
            raise RuntimeError(f"CSV 第 {reader.line_num} 行 Run 编号无效：{row['Run']}")
        if not re.fullmatch(r"SRX\d+", row["Experiment"]):
            raise RuntimeError(f"{row['Run']} Experiment 编号无效：{row['Experiment']}")
        sra_rows.append(row)

all_srr = [row["Run"] for row in sra_rows]
all_srx = {row["Experiment"] for row in sra_rows}
if len(all_srr) != EXPECTED_SRR:
    raise RuntimeError(f"SRR 数量异常：{len(all_srr)}，预期 {EXPECTED_SRR}")
if len(set(all_srr)) != len(all_srr):
    raise RuntimeError("SraRunTable 存在重复 SRR")
print("[1] SraRunTable：SRR =", len(all_srr))

# ------------------------------------------------------------
# 3. 解析 GEO SOFT：GSM → title、GSM → SRX
# 只读取正式的 !Sample_relation = SRA: 字段，不从描述文字猜测 SRX。
# ------------------------------------------------------------
gsm_title = {}
gsm_srx = defaultdict(set)
current_gsm = None
with gzip.open(SOFT, "rt", encoding="utf-8") as handle:
    for line in handle:
        line = line.rstrip("\r\n")
        if line.startswith("^SAMPLE = "):
            current_gsm = line.split("=", 1)[1].strip()
            continue
        if line.startswith("^"):
            current_gsm = None
            continue
        if current_gsm is None:
            continue
        if line.startswith("!Sample_title = "):
            title = line.split("=", 1)[1].strip()
            if current_gsm in gsm_title and gsm_title[current_gsm] != title:
                raise RuntimeError(f"{current_gsm} 存在不一致的 Sample_title")
            gsm_title[current_gsm] = title
        if line.startswith("!Sample_relation = "):
            relation = line.split("=", 1)[1].strip()
            if relation.startswith("SRA:"):
                for srx in re.findall(r"\bSRX\d+\b", relation):
                    if srx in all_srx:
                        gsm_srx[current_gsm].add(srx)

# ------------------------------------------------------------
# 3.1 建立 SRX → GSM；一个 SRX 不允许属于多个 GSM
# ------------------------------------------------------------
srx_to_gsm = {}
for gsm in sorted(gsm_srx):
    for srx in sorted(gsm_srx[gsm]):
        if srx in srx_to_gsm and srx_to_gsm[srx] != gsm:
            raise RuntimeError(f"{srx} 对应多个 GSM")
        srx_to_gsm[srx] = gsm
missing_srx = sorted(all_srx - set(srx_to_gsm))
if missing_srx:
    raise RuntimeError("以下 SRX 在 GEO 中找不到 GSM：\n" + "\n".join(missing_srx))
project_gsms = set(srx_to_gsm.values())
if len(project_gsms) != EXPECTED_GSM:
    raise RuntimeError(f"GSM 数量异常：{len(project_gsms)}，预期 {EXPECTED_GSM}")
print("[2] GEO SOFT：GSM =", len(project_gsms))

# ------------------------------------------------------------
# 4. SRR → SRX → GSM
# ------------------------------------------------------------
srr_to_gsm = []
srr_gsm = {}
for row in sra_rows:
    srr = row["Run"]
    srx = row["Experiment"]
    gsm = srx_to_gsm[srx]
    srr_gsm[srr] = gsm
    srr_to_gsm.append([srr, srx, gsm])
print("[3] 已整理 SRR_to_GSM：", len(srr_to_gsm), "行")

# ------------------------------------------------------------
# 5. GSM → SRRs；检查同一个文库的 metadata 是否一致
# ------------------------------------------------------------
def assay_modality(assay):
    """RNA-seq 对应 GEX，ATAC-seq 对应 ATAC；模糊或未知类型报错。"""
    assay_lower = assay.lower()
    is_atac = "atac" in assay_lower
    is_rna = "rna" in assay_lower
    if is_atac and not is_rna:
        return "ATAC"
    if is_rna and not is_atac:
        return "GEX"
    raise RuntimeError(f"无法唯一识别 Assay Type：{assay}")


gsm_data = {}
for row in sra_rows:
    gsm = srr_gsm[row["Run"]]
    values = {
        "Assay": row["Assay Type"],
        "Modality": assay_modality(row["Assay Type"]),
        "Tissue": row["tissue"],
        "Treatment": row["treatment"],
        "Stage": row["stage"]
    }
    if gsm not in gsm_data:
        gsm_data[gsm] = dict(values, SRRs=[])
    for key, value in values.items():
        if gsm_data[gsm][key] != value:
            raise RuntimeError(f"{gsm} 的 {key} 在不同 SRR 中不一致")
    gsm_data[gsm]["SRRs"].append(row["Run"])

n_gex_gsm = sum(data["Modality"] == "GEX" for data in gsm_data.values())
n_atac_gsm = sum(data["Modality"] == "ATAC" for data in gsm_data.values())
if n_gex_gsm != EXPECTED_SAMPLES or n_atac_gsm != EXPECTED_SAMPLES:
    raise RuntimeError(f"GSM 分类异常：GEX={n_gex_gsm}，ATAC={n_atac_gsm}")

gsm_to_srr_rows = []
for gsm in sorted(gsm_data):
    data = gsm_data[gsm]
    srrs = sorted(data["SRRs"], key=srr_key)
    gsm_to_srr_rows.append([
        gsm, data["Assay"], na(data["Tissue"]), na(data["Treatment"]),
        na(data["Stage"]), len(srrs), ",".join(srrs)
    ])
print(f"[4] 已整理 GSM_to_SRR：{n_gex_gsm} GEX + {n_atac_gsm} ATAC")

# ------------------------------------------------------------
# 6. 按原始 title 后缀配对 GEX/ATAC，再生成 Sample_ID
# 例如：Rice-scRNA-Culm-Rep1 与 Rice-scATAC-Culm-Rep1 配对。
# 不能先把 a-b 和 a_b 都转成 a_b，再当作同一样本。
# ------------------------------------------------------------
missing_title = sorted(gsm for gsm in project_gsms if not gsm_title.get(gsm))
if missing_title:
    raise RuntimeError("以下 GSM 缺少 Sample_title：\n" + "\n".join(missing_title))
gsm_title_rows = [[gsm, gsm_title[gsm]] for gsm in sorted(project_gsms)]
pairs_by_title = defaultdict(dict)
for gsm in sorted(project_gsms):
    title = gsm_title[gsm]
    match = re.fullmatch(r"Rice-sc(RNA|ATAC)-(.+)", title)
    if not match:
        raise RuntimeError(f"无法解析 {gsm} Sample_title：{title}")
    modality = "GEX" if match.group(1) == "RNA" else "ATAC"
    raw_sample = match.group(2)
    if gsm_data[gsm]["Modality"] != modality:
        raise RuntimeError(f"{gsm} 的 GEO title 与 SRA Assay Type 不一致")
    if modality in pairs_by_title[raw_sample]:
        raise RuntimeError(f"{raw_sample} 出现重复 {modality}")
    pairs_by_title[raw_sample][modality] = {"GSM": gsm, "Title": title}

pairs = {}
for raw_sample in sorted(pairs_by_title):
    pair = pairs_by_title[raw_sample]
    if set(pair) != {"GEX", "ATAC"}:
        raise RuntimeError(f"{raw_sample} 的 GEX/ATAC 配对不完整")
    sample = raw_sample.replace("-", "_")
    if sample in pairs:
        raise RuntimeError(f"不同原始 title 生成了相同 Sample_ID：{sample}")
    if not re.fullmatch(r"[A-Za-z0-9_]+_Rep[12]", sample):
        raise RuntimeError(f"Sample_ID 不是预期的 组织或时期_Rep1/Rep2 格式：{sample}")
    pairs[sample] = pair
if len(pairs) != EXPECTED_SAMPLES:
    raise RuntimeError(f"Multiome 样本数异常：{len(pairs)}，预期 {EXPECTED_SAMPLES}")

# 明确检查每个组织/时期各有 Rep1 和 Rep2，避免22个配对并不等于11组重复。
group_replicates = defaultdict(set)
for sample in pairs:
    group, replicate = sample.rsplit("_", 1)
    group_replicates[group].add(replicate)
for group, replicates in sorted(group_replicates.items()):
    if replicates != {"Rep1", "Rep2"}:
        raise RuntimeError(f"{group} 未同时包含 Rep1 和 Rep2")

pair_rows = []
for sample in sorted(pairs):
    pair = pairs[sample]
    pair_rows.append([
        sample, pair["GEX"]["GSM"], pair["ATAC"]["GSM"],
        pair["GEX"]["Title"], pair["ATAC"]["Title"]
    ])
print("[5] 已整理 GSM_pair_map：Multiome samples =", len(pairs))

# ------------------------------------------------------------
# 7. 汇总 Multiome_samples，并展开成逐 SRR 的 manifest
# 同一核样本的 GEX/ATAC 组织、处理、时期必须一致。
# Rep1/Rep2 是不同样本，不在这里合并。
# ------------------------------------------------------------
sample_rows = []
manifest = []
for sample in sorted(pairs):
    gex_gsm = pairs[sample]["GEX"]["GSM"]
    atac_gsm = pairs[sample]["ATAC"]["GSM"]
    gex = gsm_data[gex_gsm]
    atac = gsm_data[atac_gsm]
    for key in ("Tissue", "Treatment", "Stage"):
        if gex[key] != atac[key]:
            raise RuntimeError(f"{sample}：GEX/ATAC 的 {key} 不一致")
    tissue, treatment, stage = na(gex["Tissue"]), na(gex["Treatment"]), na(gex["Stage"])
    gex_srrs = sorted(gex["SRRs"], key=srr_key)
    atac_srrs = sorted(atac["SRRs"], key=srr_key)
    sample_rows.append([
        sample, tissue, treatment, stage,
        gex_gsm, len(gex_srrs), ",".join(gex_srrs),
        atac_gsm, len(atac_srrs), ",".join(atac_srrs)
    ])
    for srr in gex_srrs:
        manifest.append([sample, tissue, treatment, stage, "GEX", gex_gsm, srr])
    for srr in atac_srrs:
        manifest.append([sample, tissue, treatment, stage, "ATAC", atac_gsm, srr])

# ------------------------------------------------------------
# 7.1 最终严格检查：不遗漏、不重复、不改变 SRR 的文库类型
# ------------------------------------------------------------
final_srr = [row[6] for row in manifest]
n_gex = sum(row[4] == "GEX" for row in manifest)
n_atac = sum(row[4] == "ATAC" for row in manifest)
if len(manifest) != EXPECTED_SRR or len(set(final_srr)) != EXPECTED_SRR:
    raise RuntimeError("最终 manifest 的 SRR 数量异常，或存在重复")
if set(final_srr) != set(all_srr):
    raise RuntimeError("最终 manifest 与 SraRunTable 的 SRR 集合不一致")
if n_gex != EXPECTED_GEX_SRR or n_atac != EXPECTED_ATAC_SRR:
    raise RuntimeError(f"SRR modality 异常：GEX={n_gex}，ATAC={n_atac}")

# ------------------------------------------------------------
# 7.2 全部检查通过以后，再统一写入六个 TSV
# 各表的文件名、字段及 Sample_ID 转换方式与原脚本保持一致。
# 验证失败不会更新旧表；写入成功会覆盖同名结果。
# ------------------------------------------------------------
outputs = [
    ("SRR_to_GSM.tsv", ["SRR", "SRX", "GSM"], srr_to_gsm),
    ("GSM_to_SRR.tsv", ["GSM", "Assay", "Tissue", "Treatment", "Stage", "N_SRR", "SRRs"], gsm_to_srr_rows),
    ("GSM_title.tsv", ["GSM", "Title"], gsm_title_rows),
    ("GSM_pair_map.tsv", ["Sample_ID", "GEX_GSM", "ATAC_GSM", "GEX_Title", "ATAC_Title"], pair_rows),
    ("Multiome_samples.tsv", ["Sample_ID", "Tissue", "Treatment", "Stage", "GEX_GSM", "GEX_N_SRR", "GEX_SRRs", "ATAC_GSM", "ATAC_N_SRR", "ATAC_SRRs"], sample_rows),
    ("Multiome_SRR_manifest.tsv", ["Sample_ID", "Tissue", "Treatment", "Stage", "Modality", "GSM", "SRR"], manifest)
]
os.makedirs(META, exist_ok=True)
for filename, header, rows in outputs:
    write_tsv(os.path.join(META, filename), header, rows)

print("[6] Multiome_samples.tsv：samples =", len(sample_rows))
print(f"[7] Multiome_SRR_manifest.tsv：SRR={len(manifest)}，GEX={n_gex}，ATAC={n_atac}")
print("[OK] Step 1–7 全部完成：", META)
