#!/usr/bin/env python3
"""
CIS-BP 3.10 整理第 4 步：生成 Cluster-Buster motif 和 pySCENIC 注释。

意义：
    cisTarget 建库程序不能直接读取 CIS-BP 的 Pos/A/C/G/T 表格，需要
    每个 motif 一个 Cluster-Buster .cb 文件。pySCENIC ctx 还需要一张
    motif → MSU7 TF 的 annotations.tbl。本脚本从已经去重并检查通过的
    Step 3 结果生成标准化的 final/ 目录。后续合并 JASPAR、PlantTFDB
    和 CIS-BP 时，只读取这个 final/，不读取 original/ 或 work/。

输入：
    1. work/03_motif_TF_unique.tsv
       唯一的 Motif_ID–MSU7_gene_id 组合及其证据。
    2. work/03_PWM_inventory.tsv
       已确认每个使用中 motif 具有唯一 PWM 文件。

输出目录：
    final/
        motifs_cb_format/             每个 motif 一个 .cb 文件
        motifs_list.txt               参与扫描的 motif ID
        motif_supported_TF_list.txt   具有 motif 注释的 MSU7 TF
        motif_annotations.tbl         pySCENIC ctx 注释表
        motif_TF_relationships.tsv    完整 motif–TF 关系和证据
        motif_source_manifest.tsv     motif 来源与文件清单
        conversion_audit.tsv          PWM → .cb 转换审计
        summary.txt                   最终统计

转换原则：
    CIS-BP 文件是 position probability matrix。脚本先逐位归一化，再乘以
   固定的 1000，写成 Cluster-Buster 频数矩阵。这样保留原始碱基比例，
    同时避免 Cluster-Buster 默认 pseudocount=0.375 对 0–1 概率产生过强
    平滑。所有输出 motif ID 加上 CISBP_ 前缀，防止以后与其他数据库重名。
"""

import csv
import math
import re
import shutil
from collections import defaultdict
from pathlib import Path


# ============================================================
# 1. 输入、输出和转换参数
# ============================================================

ROOT = Path(
    "/public/home/liuzhongpeng/rice_singlecell_atlas/"
    "scenic_reproduce/reference/CISBP_3.10_rice"
)

RELATIONS = ROOT / "work/03_motif_TF_unique.tsv"
PWM_INVENTORY = ROOT / "work/03_PWM_inventory.tsv"

OUTDIR = ROOT / "final"
CB_DIR = OUTDIR / "motifs_cb_format"
MOTIF_LIST = OUTDIR / "motifs_list.txt"
TF_LIST = OUTDIR / "motif_supported_TF_list.txt"
ANNOTATIONS = OUTDIR / "motif_annotations.tbl"
RELATIONSHIPS = OUTDIR / "motif_TF_relationships.tsv"
SOURCE_MANIFEST = OUTDIR / "motif_source_manifest.tsv"
AUDIT = OUTDIR / "conversion_audit.tsv"
SUMMARY = OUTDIR / "summary.txt"

# CIS-BP PPM 每一行归一化后转换成总和为 1000 的频数。
FREQUENCY_SCALE = 1000.0

for path in (RELATIONS, PWM_INVENTORY):
    if not path.is_file():
        raise FileNotFoundError(f"找不到输入文件：{path}")

CB_DIR.mkdir(parents=True, exist_ok=True)

# final/motifs_cb_format 只保存本次生成的 CIS-BP motif，避免旧文件残留。
for old_cb in CB_DIR.glob("*.cb"):
    old_cb.unlink()


# ============================================================
# 2. 辅助函数：motif ID 和 CIS-BP PWM 解析
# ============================================================

def output_motif_id(source_id):
    """M00772_3.10 → CISBP_M00772_3.10。"""
    safe = re.sub(r"[^A-Za-z0-9_.-]", "_", source_id)
    return f"CISBP_{safe}"


def numeric(values):
    try:
        result = [float(value) for value in values]
    except ValueError:
        return None
    if not all(math.isfinite(value) and value >= 0 for value in result):
        return None
    return result


def parse_cisbp_pwm(path):
    """读取 CIS-BP 的 Pos/A/C/G/T 表格，返回 position × ACGT。"""
    lines = []
    with path.open(encoding="utf-8-sig") as handle:
        for raw in handle:
            text = raw.strip()
            if text and not text.startswith("#"):
                lines.append(re.split(r"\s+", text))

    if not lines:
        raise ValueError("PWM 文件为空")

    header = [value.upper() for value in lines[0]]
    if not all(base in header for base in "ACGT"):
        raise ValueError("表头没有完整的 A、C、G、T 列")

    base_indices = [header.index(base) for base in "ACGT"]
    matrix = []
    original_sums = []
    invalid_rows = []

    for fields in lines[1:]:
        if len(fields) <= max(base_indices):
            invalid_rows.append(fields)
            continue
        values = numeric([fields[index] for index in base_indices])
        if values is None:
            invalid_rows.append(fields)
            continue
        total = sum(values)
        if total <= 0:
            raise ValueError("PWM 中存在总和为 0 的位置")
        original_sums.append(total)
        matrix.append([value / total * FREQUENCY_SCALE for value in values])

    if not matrix:
        examples = [" ".join(fields) for fields in invalid_rows[:3]]
        raise ValueError(
            "没有读取到有效的 PWM 位置；"
            f"表头={' '.join(lines[0])!r}；"
            f"表头后的非空行数={len(lines) - 1}；"
            f"无法解析的示例={examples}"
        )

    return matrix, original_sums


def split_values(value):
    return [item for item in value.split(";") if item]


# ============================================================
# 3. 读取 Step 3 的 PWM 清单并转换成 .cb
# ============================================================

# Step 3 的关系表已经排除了空 PWM；这里只转换仍在关系表中的 motif。
with RELATIONS.open(newline="", encoding="utf-8-sig") as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    if "Motif_ID" not in (reader.fieldnames or []):
        raise ValueError("Step 3 关系表缺少 Motif_ID 字段")
    required_source_ids = {
        row["Motif_ID"].strip() for row in reader if row["Motif_ID"].strip()
    }

if not required_source_ids:
    raise ValueError("Step 3 没有留下任何具有有效 PWM 的 motif")

pwm_paths = {}
with PWM_INVENTORY.open(newline="", encoding="utf-8-sig") as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    required = {"Motif_ID", "pwm_status", "pwm_files"}
    missing = required - set(reader.fieldnames or [])
    if missing:
        raise ValueError(f"PWM 检查表缺少字段：{sorted(missing)}")

    for row in reader:
        motif = row["Motif_ID"].strip()
        if motif not in required_source_ids:
            continue
        if row["pwm_status"].strip() != "ok":
            raise ValueError(f"{motif} 的 PWM 状态不是 ok")
        paths = split_values(row["pwm_files"].strip())
        if len(paths) != 1:
            raise ValueError(f"{motif} 没有且只有一个 PWM 文件")
        pwm_paths[motif] = Path(paths[0])

if set(pwm_paths) != required_source_ids:
    missing = sorted(required_source_ids - set(pwm_paths))
    raise ValueError(f"PWM 检查表缺少 Step 3 可用 motif：{missing}")


conversion_rows = []
source_to_output = {}

for source_id in sorted(pwm_paths):
    pwm_path = pwm_paths[source_id]
    if not pwm_path.is_file():
        raise FileNotFoundError(f"PWM 文件不存在：{pwm_path}")

    try:
        matrix, original_sums = parse_cisbp_pwm(pwm_path)
    except ValueError as error:
        raise ValueError(
            "无法解析 CIS-BP PWM："
            f"Motif_ID={source_id}；文件={pwm_path}；原因={error}"
        ) from error
    motif_id = output_motif_id(source_id)
    source_to_output[source_id] = motif_id
    cb_path = CB_DIR / f"{motif_id}.cb"

    with cb_path.open("w", encoding="utf-8") as handle:
        handle.write(f">{motif_id}\n")
        for position in matrix:
            handle.write("\t".join(f"{value:.6f}" for value in position) + "\n")

    conversion_rows.append({
        "source_motif_id": source_id,
        "output_motif_id": motif_id,
        "motif_length": len(matrix),
        "original_min_row_sum": f"{min(original_sums):.8g}",
        "original_max_row_sum": f"{max(original_sums):.8g}",
        "frequency_scale": f"{FREQUENCY_SCALE:g}",
        "source_pwm": str(pwm_path),
        "output_cb": str(cb_path),
    })


with AUDIT.open("w", newline="", encoding="utf-8") as handle:
    fields = [
        "source_motif_id", "output_motif_id", "motif_length",
        "original_min_row_sum", "original_max_row_sum", "frequency_scale",
        "source_pwm", "output_cb",
    ]
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(conversion_rows)


# ============================================================
# 4. 生成 pySCENIC motif annotations.tbl
# ============================================================

annotation_fields = [
    "#motif_id",
    "motif_name",
    "motif_description",
    "source_name",
    "source_version",
    "gene_name",
    "motif_similarity_qvalue",
    "similar_motif_id",
    "similar_motif_description",
    "orthologous_identity",
    "orthologous_gene_name",
    "orthologous_species",
    "description",
]

annotation_rows = []
tf_ids = set()
manifest_evidence = defaultdict(lambda: {
    "genes": set(),
    "evidence_levels": set(),
})

with RELATIONS.open(newline="", encoding="utf-8-sig") as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    required = {
        "Motif_ID", "gene_name", "evidence_level", "evidence_count",
        "TF_ID", "TF_Name", "TF_Species", "TF_Status", "Family_Name",
        "Motif_Type", "MSource_Type", "MSource_Author", "MSource_Year",
        "PMID", "candidate_assignment",
    }
    missing = required - set(reader.fieldnames or [])
    if missing:
        raise ValueError(f"去重关系表缺少字段：{sorted(missing)}")

    for row in reader:
        source_id = row["Motif_ID"].strip()
        if source_id not in source_to_output:
            raise ValueError(f"{source_id} 没有转换后的 .cb 文件")

        gene = row["gene_name"].strip()
        tf_ids.add(gene)
        motif_id = source_to_output[source_id]
        manifest_evidence[source_id]["genes"].add(gene)
        manifest_evidence[source_id]["evidence_levels"].add(
            row["evidence_level"].strip()
        )

        # 这里是同一物种内已经确定的 motif→TF 对应，因此技术字段
        # orthologous_identity 设为 1；D/I 证据等级另存于 description。
        description = (
            f"CIS-BP 3.10; evidence_level={row['evidence_level']}; "
            f"TF_Status={row['TF_Status']}; evidence_count={row['evidence_count']}; "
            f"candidate_assignment={row['candidate_assignment']}; "
            f"Motif_Type={row['Motif_Type']}; source={row['MSource_Type']}; "
            f"author={row['MSource_Author']}; year={row['MSource_Year']}; "
            f"PMID={row['PMID']}; CISBP_TF_ID={row['TF_ID']}"
        )

        annotation_rows.append({
            "#motif_id": motif_id,
            "motif_name": source_id,
            "motif_description": row["Family_Name"],
            "source_name": "CIS-BP",
            "source_version": "3.10",
            "gene_name": gene,
            "motif_similarity_qvalue": 0,
            "similar_motif_id": "None",
            "similar_motif_description": "None",
            "orthologous_identity": 1,
            "orthologous_gene_name": row["TF_Name"],
            "orthologous_species": row["TF_Species"],
            "description": description,
        })


annotation_rows.sort(key=lambda row: (row["#motif_id"], row["gene_name"]))

with ANNOTATIONS.open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=annotation_fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(annotation_rows)

# 保存未压缩的证据字段，合并三库时可以追溯每条关系的来源。
shutil.copyfile(RELATIONS, RELATIONSHIPS)


# ============================================================
# 5. 生成统一的 motif 来源清单
# ============================================================

conversion_by_source = {
    row["source_motif_id"]: row for row in conversion_rows
}

manifest_rows = []
for source_id in sorted(source_to_output):
    conversion = conversion_by_source[source_id]
    evidence = manifest_evidence[source_id]
    manifest_rows.append({
        "motif_id": source_to_output[source_id],
        "source_motif_id": source_id,
        "source_name": "CIS-BP",
        "source_version": "3.10",
        "evidence_levels": ";".join(sorted(evidence["evidence_levels"])),
        "TF_count": len(evidence["genes"]),
        "source_PWM": conversion["source_pwm"],
        "output_cb": conversion["output_cb"],
    })

with SOURCE_MANIFEST.open("w", newline="", encoding="utf-8") as handle:
    fields = [
        "motif_id", "source_motif_id", "source_name", "source_version",
        "evidence_levels", "TF_count", "source_PWM", "output_cb",
    ]
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(manifest_rows)


# ============================================================
# 6. 输出 motif list、TF list，并做最终一致性检查
# ============================================================

motif_ids = sorted(source_to_output.values())
MOTIF_LIST.write_text("\n".join(motif_ids) + "\n", encoding="utf-8")
TF_LIST.write_text("\n".join(sorted(tf_ids)) + "\n", encoding="utf-8")

cb_ids = {path.stem for path in CB_DIR.glob("*.cb")}
annotation_motifs = {row["#motif_id"] for row in annotation_rows}
annotation_tfs = {row["gene_name"] for row in annotation_rows}
annotation_pairs = {
    (row["#motif_id"], row["gene_name"]) for row in annotation_rows
}

if set(motif_ids) != annotation_motifs:
    raise RuntimeError("motif list 与 annotations.tbl 的 motif ID 不一致")
if set(motif_ids) != cb_ids:
    raise RuntimeError("motif list 与 motifs_cb_format/ 中的 .cb ID 不一致")
if tf_ids != annotation_tfs:
    raise RuntimeError("TF list 与 annotations.tbl 的 gene_name 不一致")
if len(annotation_pairs) != len(annotation_rows):
    raise RuntimeError("annotations.tbl 中仍存在重复 motif–TF 组合")


summary_lines = [
    f"转换的 CIS-BP motif：{len(motif_ids)}",
    f"生成的 .cb 文件：{len(set(motif_ids) & cb_ids)}",
    f"最终 MSU7 TF：{len(tf_ids)}",
    f"最终 motif–TF 注释：{len(annotation_rows)}",
    f"不同 motif–TF 组合：{len(annotation_pairs)}",
    f"频数缩放总和：{FREQUENCY_SCALE:g}",
    f"motif 目录：{CB_DIR}",
    f"motif 列表：{MOTIF_LIST}",
    f"TF 列表：{TF_LIST}",
    f"注释表：{ANNOTATIONS}",
    f"完整关系表：{RELATIONSHIPS}",
    f"来源清单：{SOURCE_MANIFEST}",
    f"转换审计表：{AUDIT}",
]

SUMMARY.write_text("\n".join(summary_lines) + "\n", encoding="utf-8")
print("\n".join(summary_lines))
print(f"统计摘要：{SUMMARY}")
