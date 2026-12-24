#!/usr/bin/env python3
"""04-1：清点 config.yaml 中 motif_sources 列出的每个来源的 final 结果，逐项核对后汇总成来源清单。

输入（config.yaml）：motif_sources[*].final_dir（数量不限）、outputs.tss（gene_id_map.tsv）。
模块化改造（v2，用户决定）：来源不再写死 CIS-BP / PlantTFDB，按列表循环；每个来源必须满足
  README.md 的“标准输出约定”，不满足就在这里停止。
输出（config.yaml）：outputs.combined_sources；查看 01_summary.txt。

v2 审查后新增的检查（旧版已有：motif 列表 / .cb / 注释 / manifest / TF 列表互相一致、无重复 motif–TF）：
- 各来源的 motif ID 不能撞名（CISBP_ / PlantTFDB_ 前缀保证，这里再确认一次）；
- 每个 .cb 第一行必须是 ">文件名"；
- orthologous_identity 只能是中性兼容值1.0（不是实测相似性），q 值必须是数字；
- gene_name 必须是 LOC-Os 格式，且在 Step 01 的 TSS 基因集合中（否则排序库里没有这个 TF）。
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_utils import load_config, new_output_dir
from motif_sources import load_motif_sources

cfg = load_config()
motif_sources = load_motif_sources(cfg)  # 先检查配置，配置错就不建输出目录
step_out = new_output_dir(cfg["outputs"]["combined_sources"])

import csv
import math
import re
from collections import Counter

ANNOTATION_FIELDS = [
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
ALLOWED_IDENTITY = {1.0}  # neutral compatibility, evidence tracked separately
MSU7_PATTERN = re.compile(r"^LOC-Os\d{2}g\d{5}$")


def read_nonempty_lines(path):
    return [
        l.strip() for l in path.read_text(encoding="utf-8").splitlines() if l.strip()
    ]


tss_genes = {
    l[1:].split()[0]
    for l in Path(cfg["inputs"]["tss_fasta"]).read_text().splitlines()
    if l.startswith(">")
}
if not tss_genes:
    raise ValueError("No TSS genes")


def check_source(source_key, final_dir):
    required = {
        "motifs_list": final_dir / "motifs_list.txt",
        "annotations": final_dir / "motif_annotations.tbl",
        "manifest": final_dir / "motif_source_manifest.tsv",
        "tf_list": final_dir / "motif_supported_TF_list.txt",
        "relationships": final_dir
        / "motif_TF_relationships.tsv",  # 来源追踪用，本步只要求存在
        "cb_dir": final_dir / "motifs_cb_format",
    }
    for label, path in required.items():
        ok = path.is_dir() if label == "cb_dir" else path.is_file()
        if not ok:
            raise FileNotFoundError(f"{source_key} 缺少：{path}")

    motif_list = read_nonempty_lines(required["motifs_list"])
    if len(motif_list) != len(set(motif_list)):
        raise ValueError(f"{source_key} motifs_list.txt 存在重复 ID")
    motif_set = set(motif_list)

    cb_paths = {p.stem: p for p in required["cb_dir"].glob("*.cb")}
    if motif_set != set(cb_paths):
        raise ValueError(
            f"{source_key} motif list 与 .cb 不一致："
            f"缺少 {len(motif_set - set(cb_paths))}；多余 {len(set(cb_paths) - motif_set)}"
        )
    for motif_id, path in cb_paths.items():
        with path.open(encoding="utf-8") as handle:
            if handle.readline().strip() != f">{motif_id}":
                raise ValueError(f"{source_key} .cb 表头与文件名不一致：{path}")

    with required["annotations"].open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if list(reader.fieldnames or []) != ANNOTATION_FIELDS:
            raise ValueError(
                f"{source_key} annotations 列名或顺序不符：{reader.fieldnames}"
            )
        annotations = list(reader)

    if {r["#motif_id"] for r in annotations} != motif_set:
        raise ValueError(f"{source_key} annotations 与 motif list 不一致")
    pairs = [(r["#motif_id"], r["gene_name"]) for r in annotations]
    if len(pairs) != len(set(pairs)):
        raise ValueError(f"{source_key} annotations 存在重复 motif–TF 组合")

    for r in annotations:
        identity = float(r["orthologous_identity"])
        qvalue = float(r["motif_similarity_qvalue"])
        if identity not in ALLOWED_IDENTITY:
            raise ValueError(
                f"{source_key} {r['#motif_id']} identity={identity} 不是中性兼容1.0"
            )
        if not math.isfinite(qvalue):
            raise ValueError(f"{source_key} {r['#motif_id']} q 值不是有限数")
        if not MSU7_PATTERN.match(r["gene_name"]):
            raise ValueError(f"{source_key} gene_name 不是 LOC-Os：{r['gene_name']}")
        if r["gene_name"] not in tss_genes:
            raise ValueError(f"{source_key} TF 不在 TSS 基因集合：{r['gene_name']}")

    tf_list = set(read_nonempty_lines(required["tf_list"]))
    if tf_list != {r["gene_name"] for r in annotations}:
        raise ValueError(f"{source_key} TF list 与 annotations 不一致")

    with required["manifest"].open(newline="", encoding="utf-8-sig") as handle:
        manifest = list(csv.DictReader(handle, delimiter="\t"))
    if {r["motif_id"] for r in manifest} != motif_set:
        raise ValueError(f"{source_key} manifest 与 motif list 不一致")

    annotation_count = Counter(r["#motif_id"] for r in annotations)
    inventory = [
        {
            "source_key": source_key,
            "source_motif_id": m,
            "cb_file": str(cb_paths[m]),
            "TF_count": annotation_count[m],
        }
        for m in motif_list
    ]
    tagged = [
        {
            "source_key": source_key,
            "source_motif_id": r["#motif_id"],
            **{f: r[f] for f in ANNOTATION_FIELDS},
        }
        for r in annotations
    ]
    identity_counts = Counter(float(r["orthologous_identity"]) for r in annotations)
    return inventory, tagged, len(tf_list), identity_counts


all_inventory, all_annotations, summary = [], [], []
for source in motif_sources:
    source_key, final_dir = source["key"], source["final_dir"]
    inventory, annotations, tf_count, ids = check_source(source_key, final_dir)
    all_inventory.extend(inventory)
    all_annotations.extend(annotations)
    summary.append(
        f"{source_key}：{len(inventory)} 个 motif；{len(annotations)} 条 motif–TF；"
        f"{tf_count} 个 TF；neutral identity1={ids.get(1.0, 0)}"
    )

# 各来源 motif ID 撞名检查（ID 需带来源前缀，例如 CISBP_ / PlantTFDB_）
id_counts = Counter(r["source_motif_id"] for r in all_inventory)
collisions = [m for m, c in id_counts.items() if c > 1]
if collisions:
    raise ValueError(f"来源之间 motif ID 撞名：{collisions[:5]}")

with (step_out / "01_source_motif_inventory.tsv").open(
    "w", newline="", encoding="utf-8"
) as handle:
    writer = csv.DictWriter(
        handle,
        fieldnames=["source_key", "source_motif_id", "cb_file", "TF_count"],
        delimiter="\t",
    )
    writer.writeheader()
    writer.writerows(all_inventory)
with (step_out / "01_source_annotations.tsv").open(
    "w", newline="", encoding="utf-8"
) as handle:
    writer = csv.DictWriter(
        handle,
        fieldnames=["source_key", "source_motif_id"] + ANNOTATION_FIELDS,
        delimiter="\t",
    )
    writer.writeheader()
    writer.writerows(all_annotations)

summary += [
    f"合并前 motif 文件总数：{len(all_inventory)}",
    f"合并前 motif–TF 注释总数：{len(all_annotations)}",
    (
        "来源之间 motif ID 撞名：0"
        if len(motif_sources) > 1
        else "来源只有 1 个，不检查撞名"
    ),
    "全部 TF 在 TSS 基因集合中：是",
]
(step_out / "01_summary.txt").write_text("\n".join(summary) + "\n", encoding="utf-8")
print("\n".join(summary))
