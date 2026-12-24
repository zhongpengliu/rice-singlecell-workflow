#!/usr/bin/env python3
"""清点两套有效参考与 motif–TF 注释。

输入（config.yaml）：outputs.cisbp_final、outputs.plant_final。
输出（config.yaml）：outputs.combined_sources；查看 01_summary.txt。
当前步骤独立运行，完成后停止。
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config_utils import load_config, new_output_dir

cfg = load_config()
step_out = new_output_dir(cfg["outputs"]["combined_sources"])

import csv
from collections import Counter






ANNOTATION_FIELDS = [
    "#motif_id", "motif_name", "motif_description", "source_name",
    "source_version", "gene_name", "motif_similarity_qvalue",
    "similar_motif_id", "similar_motif_description", "orthologous_identity",
    "orthologous_gene_name", "orthologous_species", "description",
]


def read_nonempty_lines(path):
    return [line.strip() for line in path.read_text(encoding="utf-8").splitlines()
            if line.strip()]


def check_source(source_key, final_dir):
    required = {
        "motifs_list": final_dir / "motifs_list.txt",
        "annotations": final_dir / "motif_annotations.tbl",
        "manifest": final_dir / "motif_source_manifest.tsv",
        "tf_list": final_dir / "motif_supported_TF_list.txt",
        "cb_dir": final_dir / "motifs_cb_format",
    }
    for label, path in required.items():
        if label == "cb_dir":
            if not path.is_dir():
                raise FileNotFoundError(f"{source_key} 缺少目录：{path}")
        elif not path.is_file():
            raise FileNotFoundError(f"{source_key} 缺少文件：{path}")

    motif_list = read_nonempty_lines(required["motifs_list"])
    if len(motif_list) != len(set(motif_list)):
        raise ValueError(f"{source_key} motifs_list.txt 存在重复 ID")
    motif_set = set(motif_list)

    cb_paths = {path.stem: path for path in required["cb_dir"].glob("*.cb")}
    if motif_set != set(cb_paths):
        raise ValueError(
            f"{source_key} motif list 与 .cb 不一致："
            f"缺少CB={len(motif_set - set(cb_paths))}；"
            f"多余CB={len(set(cb_paths) - motif_set)}"
        )

    with required["annotations"].open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = set(ANNOTATION_FIELDS) - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{source_key} annotations 缺少字段：{sorted(missing)}")
        annotations = list(reader)

    annotation_motifs = {row["#motif_id"] for row in annotations}
    if annotation_motifs != motif_set:
        raise ValueError(f"{source_key} annotations 与 motif list 不一致")

    pairs = [(row["#motif_id"], row["gene_name"]) for row in annotations]
    if len(pairs) != len(set(pairs)):
        raise ValueError(f"{source_key} annotations 存在重复 motif–TF 组合")

    tf_list = set(read_nonempty_lines(required["tf_list"]))
    annotation_tfs = {row["gene_name"] for row in annotations}
    if tf_list != annotation_tfs:
        raise ValueError(f"{source_key} TF list 与 annotations 不一致")

    with required["manifest"].open(newline="", encoding="utf-8-sig") as handle:
        manifest = list(csv.DictReader(handle, delimiter="\t"))
    manifest_motifs = {row["motif_id"] for row in manifest}
    if manifest_motifs != motif_set:
        raise ValueError(f"{source_key} manifest 与 motif list 不一致")

    annotation_count = Counter(row["#motif_id"] for row in annotations)
    inventory = []
    for motif_id in motif_list:
        inventory.append({
            "source_key": source_key,
            "source_motif_id": motif_id,
            "cb_file": str(cb_paths[motif_id]),
            "TF_count": annotation_count[motif_id],
        })

    tagged_annotations = []
    for row in annotations:
        tagged_annotations.append({
            "source_key": source_key,
            "source_motif_id": row["#motif_id"],
            **{field: row[field] for field in ANNOTATION_FIELDS},
        })

    return inventory, tagged_annotations, len(tf_list)


cisbp_final = Path(cfg["outputs"]["cisbp_final"])
plant_final = Path(cfg["outputs"]["plant_final"])
work = step_out

sources = {
    "CISBP_3.10": cisbp_final,
    "PlantTFDB_v5": plant_final,
}

all_inventory = []
all_annotations = []
summary = []

for source_key, final_dir in sources.items():
    inventory, annotations, tf_count = check_source(source_key, final_dir)
    all_inventory.extend(inventory)
    all_annotations.extend(annotations)
    summary.append(
        f"{source_key}：{len(inventory)} 个 motif；"
        f"{len(annotations)} 条 motif–TF；{tf_count} 个 TF"
    )

inventory_out = work / "01_source_motif_inventory.tsv"
with inventory_out.open("w", newline="", encoding="utf-8") as handle:
    fields = ["source_key", "source_motif_id", "cb_file", "TF_count"]
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(all_inventory)

annotations_out = work / "01_source_annotations.tsv"
with annotations_out.open("w", newline="", encoding="utf-8") as handle:
    fields = ["source_key", "source_motif_id"] + ANNOTATION_FIELDS
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(all_annotations)

summary.extend([
    f"合并前 motif 文件总数：{len(all_inventory)}",
    f"合并前 motif–TF 注释总数：{len(all_annotations)}",
])
(work / "01_summary.txt").write_text("\n".join(summary) + "\n", encoding="utf-8")

print("\n".join(summary))
print(f"motif 清单：{inventory_out}")
print(f"注释清单：{annotations_out}")
print(f"统计摘要：{work / '01_summary.txt'}")

