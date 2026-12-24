#!/usr/bin/env python3
"""
PlantTFDB v5 整理第 1 步：提取日本晴水稻 TF、motif 和证据记录。

意义：
    PlantTFDB 的 motif 信息表记录“哪个 TF 对应哪个 motif”，TF 列表则
    给出全部候选转录因子。本脚本只整理表格，不解析 motif 数学矩阵。

输入：
    original/Osj_TF_binding_motifs_information.txt
    original/Osj_TF_list.txt.gz

输出：
    work/01_motif_TF_records.tsv     具有 motif 的 TF–motif 关系
    work/01_TF_catalog.tsv           全部 TF 转录本和 MSU7 locus
    work/01_all_TF_catalog_MSU7.txt  去重后的全部候选 TF
    work/01_summary.txt              数量与证据统计
"""

import argparse
import csv
import gzip
import re
from collections import Counter, defaultdict
from pathlib import Path


DEFAULT_ROOT = Path(
    "/public/home/liuzhongpeng/rice_singlecell_atlas/"
    "scenic_reproduce/reference/PlantTFDB_v5_rice"
)


def normalize_msu7(value):
    """LOC_Os01g01010.1 → LOC-Os01g01010。"""
    gene = re.sub(r"\.\d+$", "", value.strip())
    return gene.replace("LOC_Os", "LOC-Os", 1)


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--root", type=Path, default=DEFAULT_ROOT,
        help=f"PlantTFDB 工作目录；默认：{DEFAULT_ROOT}",
    )
    return parser.parse_args()


args = parse_args()
root = args.root.expanduser().resolve()
original = root / "original"
work = root / "work"
work.mkdir(parents=True, exist_ok=True)

info_file = original / "Osj_TF_binding_motifs_information.txt"
tf_file = original / "Osj_TF_list.txt.gz"
relations_out = work / "01_motif_TF_records.tsv"
catalog_out = work / "01_TF_catalog.tsv"
tf_list_out = work / "01_all_TF_catalog_MSU7.txt"
summary_out = work / "01_summary.txt"

for path in (info_file, tf_file):
    if not path.is_file():
        raise FileNotFoundError(f"找不到输入文件：{path}")


# ============================================================
# 1. 读取 269 条具有 motif 的 TF 记录
# ============================================================

with info_file.open(newline="", encoding="utf-8-sig") as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    required = {
        "Gene_id", "Family", "Matrix_id", "Species", "Method",
        "Datasource", "Datasource_ID",
    }
    missing = required - set(reader.fieldnames or [])
    if missing:
        raise ValueError(f"motif 信息表缺少字段：{sorted(missing)}")
    raw_relations = list(reader)

relations = []
for row in raw_relations:
    source_gene = row["Gene_id"].strip()
    matrix_id = row["Matrix_id"].strip()
    datasource = row["Datasource"].strip()
    datasource_id = row["Datasource_ID"].strip()

    if not source_gene or not matrix_id:
        raise ValueError("motif 信息表存在空 Gene_id 或 Matrix_id")

    if datasource.startswith("PMID:"):
        evidence = "rice_direct"
    elif datasource_id.lower().startswith("transfer from "):
        evidence = "cross_species_transfer"
    else:
        evidence = "other"

    relations.append({
        "source_gene_id": source_gene,
        "MSU7_gene_id": normalize_msu7(source_gene),
        "family": row["Family"].strip(),
        "matrix_id": matrix_id,
        "species": row["Species"].strip(),
        "method": row["Method"].strip(),
        "datasource": datasource,
        "datasource_id": datasource_id,
        "evidence_class": evidence,
    })

pair_counts = Counter((x["source_gene_id"], x["matrix_id"]) for x in relations)
duplicates = [pair for pair, count in pair_counts.items() if count > 1]
if duplicates:
    raise ValueError(f"信息表存在重复 Gene_id–Matrix_id：{duplicates[:5]}")

with relations_out.open("w", newline="", encoding="utf-8") as handle:
    fields = list(relations[0])
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(relations)


# ============================================================
# 2. 读取全部 2,408 个 TF 转录本，并折叠成 MSU7 locus
# ============================================================

with gzip.open(tf_file, "rt", newline="", encoding="utf-8-sig") as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    required = {"TF_ID", "Gene_ID", "Family"}
    missing = required - set(reader.fieldnames or [])
    if missing:
        raise ValueError(f"TF 列表缺少字段：{sorted(missing)}")
    raw_catalog = list(reader)

catalog = []
families_by_gene = defaultdict(set)
for row in raw_catalog:
    gene = normalize_msu7(row["Gene_ID"])
    catalog.append({
        "TF_ID": row["TF_ID"].strip(),
        "source_Gene_ID": row["Gene_ID"].strip(),
        "MSU7_gene_id": gene,
        "Family": row["Family"].strip(),
    })
    families_by_gene[gene].add(row["Family"].strip())

with catalog_out.open("w", newline="", encoding="utf-8") as handle:
    fields = ["TF_ID", "source_Gene_ID", "MSU7_gene_id", "Family"]
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(catalog)

all_tfs = sorted(families_by_gene)
tf_list_out.write_text("\n".join(all_tfs) + "\n", encoding="utf-8")

motif_tfs = {x["MSU7_gene_id"] for x in relations}
not_in_catalog = sorted(motif_tfs - set(all_tfs))
if not_in_catalog:
    raise ValueError(f"具有 motif 的 TF 不在 PlantTFDB TF 列表中：{not_in_catalog}")


# ============================================================
# 3. 保存统计
# ============================================================

evidence_counts = Counter(x["evidence_class"] for x in relations)
summary_lines = [
    f"TF–motif 关系：{len(relations)}",
    f"具有 motif 的不同 TF：{len(motif_tfs)}",
    f"不同 Matrix_id：{len({x['matrix_id'] for x in relations})}",
    f"水稻直接证据关系：{evidence_counts['rice_direct']}",
    f"跨物种转移关系：{evidence_counts['cross_species_transfer']}",
    f"其他证据关系：{evidence_counts['other']}",
    f"全部 TF 转录本：{len(catalog)}",
    f"全部候选 MSU7 TF locus：{len(all_tfs)}",
]
summary_out.write_text("\n".join(summary_lines) + "\n", encoding="utf-8")

print("\n".join(summary_lines))
print(f"关系表：{relations_out}")
print(f"全部 TF 表：{catalog_out}")
print(f"全部候选 TF 列表：{tf_list_out}")
print(f"统计摘要：{summary_out}")

