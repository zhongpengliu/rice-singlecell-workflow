#!/usr/bin/env python3
"""03-1：读取 PlantTFDB 的 TF–motif 关系表和全部 TF 目录，并标记证据等级。

输入（config.yaml）：inputs.plant_info、inputs.plant_tf_list。
输出（config.yaml）：outputs.plant_records；查看 01_summary.txt。

v2 审查后的改动（详见 00_notes/03_planttfdb_review.md）：
- 新增格式检查：Gene_id 必须是 MSU7 locus（LOC_OsXXgXXXXX），Species 必须是粳稻；
  不认识的证据类型直接报错，不再默默记为 other。
- “transfer from 基因(物种)”在这里解析成 origin_gene / origin_species 两列，
  04 直接使用，不再在 04 里用正则二次猜测。
- 其余逻辑（ID 规范化、重复检查、TF 目录折叠到 locus）与旧版相同。
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config_utils import load_config, new_output_dir

cfg = load_config()
step_out = new_output_dir(cfg["outputs"]["plant_records"])

import csv
import gzip
import re
from collections import Counter, defaultdict

RICE_SPECIES = "Oryza sativa subsp. japonica"
MSU_LOCUS = re.compile(r"^LOC_Os\d{2}g\d{5}$")
TRANSFER = re.compile(r"^transfer from\s+([^()]+?)\s*\(([^()]+)\)\s*$", re.IGNORECASE)


def normalize_msu7(value):
    """LOC_Os01g01010.1 → LOC-Os01g01010（pySCENIC 内部使用 LOC-Os）。"""
    gene = re.sub(r"\.\d+$", "", value.strip())
    return gene.replace("LOC_Os", "LOC-Os", 1)


info_file = Path(cfg["inputs"]["plant_info"])
tf_file = Path(cfg["inputs"]["plant_tf_list"])
relations_out = step_out / "01_motif_TF_records.tsv"
catalog_out = step_out / "01_TF_catalog.tsv"
tf_list_out = step_out / "01_all_TF_catalog_MSU7.txt"
summary_out = step_out / "01_summary.txt"

for path in (info_file, tf_file):
    if not path.is_file():
        raise FileNotFoundError(f"找不到输入文件：{path}")


# ============================================================
# 1. 读取有 motif 的 TF 记录（PlantTFDB v5 Osj：269 行）
# ============================================================

with info_file.open(newline="", encoding="utf-8-sig") as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    required = {"Gene_id", "Family", "Matrix_id", "Species", "Method",
                "Datasource", "Datasource_ID"}
    missing = required - set(reader.fieldnames or [])
    if missing:
        raise ValueError(f"motif 信息表缺少字段：{sorted(missing)}")
    raw_relations = list(reader)

relations = []
for row in raw_relations:
    source_gene = row["Gene_id"].strip()
    matrix_id = row["Matrix_id"].strip()
    species = row["Species"].strip()
    datasource = row["Datasource"].strip()
    datasource_id = row["Datasource_ID"].strip()

    if not source_gene or not matrix_id:
        raise ValueError("motif 信息表存在空 Gene_id 或 Matrix_id")
    # 检查 1：必须是 MSU7 locus（允许带 .1 之类的转录本后缀，规范化时去掉）
    if not MSU_LOCUS.match(re.sub(r"\.\d+$", "", source_gene)):
        raise ValueError(f"Gene_id 不是 MSU7 locus：{source_gene}")
    # 检查 2：Osj 文件里的 TF 必须都是粳稻基因（motif 可以来自别的物种，但 TF 本身是水稻的）
    if species != RICE_SPECIES:
        raise ValueError(f"{source_gene} 的 Species 不是粳稻：{species}")

    # 证据等级：
    #   rice_direct            = Datasource 是 PMID（PlantTFDB 收录的水稻蛋白实验 motif）
    #   cross_species_transfer = PlantTFDB 按同源关系从其他物种转移来的 motif
    transfer = TRANSFER.match(datasource_id)
    if datasource.startswith("PMID:"):
        evidence = "rice_direct"
        origin_gene, origin_species = source_gene, species
    elif datasource == "PlantTFDB" and transfer:
        evidence = "cross_species_transfer"
        origin_gene, origin_species = transfer.group(1).strip(), transfer.group(2).strip()
    else:
        # 旧版记为 other 后继续；v2 改为报错，避免未知来源混进注释表。
        raise ValueError(
            f"无法识别的证据类型：{source_gene} {matrix_id} "
            f"Datasource={datasource!r} Datasource_ID={datasource_id!r}"
        )

    relations.append({
        "source_gene_id": source_gene,
        "MSU7_gene_id": normalize_msu7(source_gene),
        "family": row["Family"].strip(),
        "matrix_id": matrix_id,
        "species": species,
        "method": row["Method"].strip(),
        "datasource": datasource,
        "datasource_id": datasource_id,
        "evidence_class": evidence,
        "origin_gene": origin_gene,
        "origin_species": origin_species,
    })

pair_counts = Counter((x["source_gene_id"], x["matrix_id"]) for x in relations)
duplicates = [pair for pair, count in pair_counts.items() if count > 1]
if duplicates:
    raise ValueError(f"信息表存在重复 Gene_id–Matrix_id：{duplicates[:5]}")

with relations_out.open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(relations[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(relations)


# ============================================================
# 2. 读取全部 TF 转录本（2,408 条），折叠成 MSU7 locus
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
    gene_raw = row["Gene_ID"].strip()
    if not MSU_LOCUS.match(re.sub(r"\.\d+$", "", gene_raw)):
        raise ValueError(f"TF 列表的 Gene_ID 不是 MSU7 locus：{gene_raw}")
    gene = normalize_msu7(gene_raw)
    catalog.append({
        "TF_ID": row["TF_ID"].strip(),
        "source_Gene_ID": gene_raw,
        "MSU7_gene_id": gene,
        "Family": row["Family"].strip(),
    })
    families_by_gene[gene].add(row["Family"].strip())

with catalog_out.open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=["TF_ID", "source_Gene_ID", "MSU7_gene_id", "Family"],
                            delimiter="\t")
    writer.writeheader()
    writer.writerows(catalog)

all_tfs = sorted(families_by_gene)
tf_list_out.write_text("\n".join(all_tfs) + "\n", encoding="utf-8")

motif_tfs = {x["MSU7_gene_id"] for x in relations}
not_in_catalog = sorted(motif_tfs - set(all_tfs))
if not_in_catalog:
    raise ValueError(f"具有 motif 的 TF 不在 PlantTFDB TF 列表中：{not_in_catalog}")

# 同一 locus 的不同转录本被归到不同家族（如 MYB / MYB_related）只记录，不影响后续。
multi_family = sorted(g for g, fams in families_by_gene.items() if len(fams) > 1)


# ============================================================
# 3. 统计
# ============================================================

evidence_counts = Counter(x["evidence_class"] for x in relations)
origin_species = Counter(x["origin_species"] for x in relations
                         if x["evidence_class"] == "cross_species_transfer")
summary_lines = [
    f"TF–motif 关系：{len(relations)}",
    f"具有 motif 的不同 TF：{len(motif_tfs)}",
    f"不同 Matrix_id：{len({x['matrix_id'] for x in relations})}",
    f"水稻直接证据关系（rice_direct）：{evidence_counts['rice_direct']}",
    f"跨物种转移关系（cross_species_transfer）：{evidence_counts['cross_species_transfer']}",
    "转移来源物种：" + "；".join(f"{k} {v}" for k, v in origin_species.most_common()),
    "实验方法：" + "；".join(f"{k} {v}" for k, v in Counter(x["method"] for x in relations).most_common()),
    f"全部 TF 转录本：{len(catalog)}",
    f"全部候选 MSU7 TF locus：{len(all_tfs)}",
    f"转录本归属多个家族的 locus（仅记录）：{len(multi_family)} {','.join(multi_family)}",
]
summary_out.write_text("\n".join(summary_lines) + "\n", encoding="utf-8")
print("\n".join(summary_lines))
print(f"关系表：{relations_out}")
print(f"全部 TF 表：{catalog_out}")
print(f"全部候选 TF 列表：{tf_list_out}")
