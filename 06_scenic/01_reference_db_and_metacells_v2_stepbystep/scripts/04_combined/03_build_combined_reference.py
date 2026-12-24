#!/usr/bin/env python3
"""04-3：写出合并后的 motif 参考：.cb、motif 列表、TF 列表、pySCENIC 注释表和来源清单。

输入（config.yaml）：outputs.combined_sources、outputs.combined_matrices、
                    motif_sources[*].final_dir（只读可选的 all_TF_catalog_MSU7.txt）。
输出（config.yaml）：outputs.combined_final；查看 summary.txt、motif_annotations.tbl、motifs_cb_format/。

保持旧版规则（已审查）：
- 每个等价组写一个 .cb（RiceCombined_<hash>），矩阵按标准方向，行和 1000，不加概率下限；
- 同一合并 motif + 同一 TF 只保留一行注释：identity 取最大（直接证据优先），q 值取最小，
  来源名称 / 来源 motif / description 全部拼接保留；不同 TF 的注释全部保留；
- 候选 TF 并集 = motif 支持的 TF ∪ 各来源提供的全部 TF 目录（all_TF_catalog_MSU7.txt，可选；
  当前只有 PlantTFDB 提供）（给 GRNBoost2 用）。

v2 改动：
- identity 输出统一写成 1.0 / 0.5（旧版写成 1 / 0.5，数值相同，只是格式）；
- 来源清单增加每个来源 motif 相对标准方向的 orientation，方便以后画 logo 时还原方向；
- 摘要增加 identity 分布和“合并后 identity 被提升”的条数；
- 用户决定（选项 B）：02 已把只差舍入的 39 个 PlantTFDB motif 并入 CIS-BP，本步照常汇总注释，
  manifest 增加 merge_rules 列（exact_8dp / tolerance_1e-4_into_CISBP）。
- 模块化改造：来源目录从 config.yaml 的 motif_sources 循环读取，不再写死两库；本步逻辑不变。
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_utils import load_config, new_output_dir
from motif_sources import load_motif_sources

cfg = load_config()
motif_sources = load_motif_sources(cfg)
step_out = new_output_dir(cfg["outputs"]["combined_final"])

import csv
import shutil
from collections import defaultdict, Counter


def join_unique(rows, field, separator=";"):
    return separator.join(sorted({row[field] for row in rows if row.get(field)}))


final = step_out
cb_dir = final / "motifs_cb_format"
cb_dir.mkdir(parents=True)

annotations_file = Path(cfg["outputs"]["combined_sources"]) / "01_source_annotations.tsv"
equivalence_file = Path(cfg["outputs"]["combined_matrices"]) / "02_motif_equivalence.tsv"
matrices_file = Path(cfg["outputs"]["combined_matrices"]) / "02_combined_matrices.tsv"
for path in (annotations_file, equivalence_file, matrices_file):
    if not path.is_file():
        raise FileNotFoundError(f"缺少前一步结果：{path}")

with equivalence_file.open(newline="", encoding="utf-8-sig") as handle:
    equivalence = list(csv.DictReader(handle, delimiter="\t"))
source_to_combined = {(r["source_key"], r["source_motif_id"]): r["combined_motif_id"] for r in equivalence}
with annotations_file.open(newline="", encoding="utf-8-sig") as handle:
    source_annotations = list(csv.DictReader(handle, delimiter="\t"))
with matrices_file.open(newline="", encoding="utf-8-sig") as handle:
    matrix_rows = list(csv.DictReader(handle, delimiter="\t"))


# 1. 写 .cb
matrices = defaultdict(list)
for row in matrix_rows:
    matrices[row["combined_motif_id"]].append(row)
for motif_id, rows in matrices.items():
    rows.sort(key=lambda r: int(r["position"]))
    with (cb_dir / f"{motif_id}.cb").open("w", encoding="utf-8") as handle:
        handle.write(f">{motif_id}\n")
        for r in rows:
            handle.write("\t".join(r[b] for b in "ACGT") + "\n")


# 2. 来源注释映射到合并 motif，并按 (motif, TF) 汇总
mapped = []
for row in source_annotations:
    key = (row["source_key"], row["source_motif_id"])
    if key not in source_to_combined:
        raise ValueError(f"来源注释没有 motif 映射：{key}")
    mapped.append({"combined_motif_id": source_to_combined[key], **row})

with (final / "source_motif_TF_relationships.tsv").open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(mapped[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(mapped)

by_pair = defaultdict(list)
for row in mapped:
    by_pair[(row["combined_motif_id"], row["gene_name"])].append(row)

annotation_fields = [
    "#motif_id", "motif_name", "motif_description", "source_name",
    "source_version", "gene_name", "motif_similarity_qvalue",
    "similar_motif_id", "similar_motif_description", "orthologous_identity",
    "orthologous_gene_name", "orthologous_species", "description",
]
combined_annotations = []
identity_raised = 0
for (motif_id, gene_name), rows in sorted(by_pair.items()):
    identities = [float(r["orthologous_identity"]) for r in rows]
    if len(set(identities)) > 1:
        identity_raised += 1
    combined_annotations.append({
        "#motif_id": motif_id,
        "motif_name": join_unique(rows, "source_motif_id"),
        "motif_description": join_unique(rows, "motif_description"),
        "source_name": join_unique(rows, "source_name"),
        "source_version": join_unique(rows, "source_version"),
        "gene_name": gene_name,
        "motif_similarity_qvalue": f"{min(float(r['motif_similarity_qvalue']) for r in rows):g}",
        "similar_motif_id": join_unique(rows, "similar_motif_id"),
        "similar_motif_description": join_unique(rows, "similar_motif_description"),
        "orthologous_identity": f"{max(identities):.1f}",
        "orthologous_gene_name": join_unique(rows, "orthologous_gene_name"),
        "orthologous_species": join_unique(rows, "orthologous_species"),
        "description": " | ".join(sorted({f"[{r['source_key']}] {r['description']}" for r in rows})),
    })

with (final / "motif_annotations.tbl").open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=annotation_fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(combined_annotations)


# 3. 列表、候选 TF、来源清单
motif_ids = sorted(matrices)
motif_tfs = sorted({r["gene_name"] for r in combined_annotations})
(final / "motifs_list.txt").write_text("\n".join(motif_ids) + "\n", encoding="utf-8")
(final / "motif_supported_TF_list.txt").write_text("\n".join(motif_tfs) + "\n", encoding="utf-8")

candidate_tfs = set(motif_tfs)
for catalog in (s["final_dir"] / "all_TF_catalog_MSU7.txt" for s in motif_sources):
    if catalog.is_file():
        candidate_tfs |= {l.strip() for l in catalog.read_text(encoding="utf-8").splitlines() if l.strip()}
(final / "all_candidate_TF_list.txt").write_text("\n".join(sorted(candidate_tfs)) + "\n", encoding="utf-8")

eq_by_combined = defaultdict(list)
for r in equivalence:
    eq_by_combined[r["combined_motif_id"]].append(r)
pairs_by_motif = defaultdict(set)
for r in combined_annotations:
    pairs_by_motif[r["#motif_id"]].add(r["gene_name"])
manifest_rows = [{
    "motif_id": m,
    "source_databases": join_unique(eq_by_combined[m], "source_key"),
    "source_motif_ids": join_unique(eq_by_combined[m], "source_motif_id"),
    "source_orientations": ";".join(f"{r['source_motif_id']}:{r['orientation_to_canonical']}"
                                    for r in sorted(eq_by_combined[m], key=lambda x: x["source_motif_id"])),
    "merge_rules": join_unique(eq_by_combined[m], "merge_rule"),
    "source_motif_count": len(eq_by_combined[m]),
    "TF_count": len(pairs_by_motif[m]),
    "matrix_fingerprint": eq_by_combined[m][0]["matrix_fingerprint"],
    "output_cb": str(cb_dir / f"{m}.cb"),
} for m in motif_ids]
with (final / "motif_source_manifest.tsv").open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(manifest_rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(manifest_rows)

shutil.copyfile(equivalence_file, final / "source_motif_to_combined_motif.tsv")

source_pairs = {(r["source_key"], r["source_motif_id"], r["gene_name"]) for r in mapped}
cross_supported = sum(len({r["source_key"] for r in rows}) > 1 for rows in by_pair.values())
identity_counts = Counter(r["orthologous_identity"] for r in combined_annotations)
summary = [
    f"合并前来源 motif 文件：{len(equivalence)}",
    f"合并后唯一 motif 数学矩阵：{len(motif_ids)}",
    f"其中含选项 B 舍入容差合并的 motif：{sum('tolerance' in r.get('merge_rule', '') for r in equivalence)}",
    f"合并前来源 motif–TF 关系：{len(source_pairs)}",
    f"合并后唯一 motif–TF 关系：{len(combined_annotations)}",
    f"同时受{'两' if len(motif_sources) == 2 else ' ≥2 '}个数据库支持的 motif–TF 关系：{cross_supported}",
    f"合并时 identity 不一致、取最大值的 motif–TF：{identity_raised}",
    f"identity 分布：1.0={identity_counts.get('1.0', 0)}；0.5={identity_counts.get('0.5', 0)}",
    f"具有 motif 支持的 MSU7 TF：{len(motif_tfs)}",
    f"GRN 候选 TF 并集：{len(candidate_tfs)}",
    "矩阵未加概率下限（主流程决定；加下限版本以后作为敏感性分析）",
]
(final / "summary.txt").write_text("\n".join(summary) + "\n", encoding="utf-8")
print("\n".join(summary))
