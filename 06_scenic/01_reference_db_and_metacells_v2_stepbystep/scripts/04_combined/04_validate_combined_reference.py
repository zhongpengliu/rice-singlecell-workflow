#!/usr/bin/env python3
"""04-4：独立验证合并参考（只读 final，不改任何文件）。

输入（config.yaml）：outputs.combined_final、outputs.combined_sources、outputs.tss。
输出（config.yaml）：outputs.combined_validation；查看 validation_report.txt。

旧版已有的检查：motif 列表 / .cb / 注释 / manifest 的 ID 一致；无重复 motif–TF；TF 为 LOC-Os；
.cb 行和 ≈1000；来源关系映射正确；TF 列表与注释一致；候选 TF 覆盖 motif TF。
v2 新增：
- 往返检查（选项 B 合并的 motif 阈值放宽到容差 1e-4）：每个来源 .cb（motif_sources 各 final）归一化后，与它所属合并 .cb
  （正向或反向互补）逐格差 ≤ 1e-6，确认合并没有改动任何矩阵；
- 合并前每条来源 motif–TF 关系都能在合并注释中找到，且合并后 identity ≥ 来源 identity；
- identity 只有 1.0 / 0.5；q 值都是 0；
- 所有 TF（含候选 TF）都在 Step 01 TSS 基因集合中；
- .cb 文件名、表头、motif 列表三者一致（create_cisTarget_databases 按文件名找 motif）。
pySCENIC 自己的读取函数在 slurm 里用容器单独测试。
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_utils import load_config, new_output_dir
from motif_sources import load_motif_sources, combined_params, tol_label

cfg = load_config()
motif_sources = load_motif_sources(cfg)
TOLERANCE = combined_params(cfg)["tolerance"]
step_out = new_output_dir(cfg["outputs"]["combined_validation"])

import csv
import math
import re
from collections import defaultdict

MSU7_PATTERN = re.compile(r"^LOC-Os\d{2}g\d{5}$")
TOL = 1e-6


def read_lines(path):
    return {l.strip() for l in path.read_text(encoding="utf-8").splitlines() if l.strip()}


def read_tsv(path):
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_prob(path):
    lines = path.read_text(encoding="utf-8").splitlines()
    rows = [[float(v) for v in l.split()] for l in lines[1:] if l.strip()]
    return lines[0].strip(), rows, [[v / sum(r) for v in r] for r in rows]


def rc(m):
    return [r[::-1] for r in m[::-1]]


final = Path(cfg["outputs"]["combined_final"])
required = ["motifs_list.txt", "motif_supported_TF_list.txt", "all_candidate_TF_list.txt",
            "motif_annotations.tbl", "motif_source_manifest.tsv",
            "source_motif_to_combined_motif.tsv", "source_motif_TF_relationships.tsv"]
for name in required:
    if not (final / name).is_file():
        raise FileNotFoundError(final / name)

with (Path(cfg["outputs"]["tss"]) / "gene_id_map.tsv").open(newline="", encoding="utf-8") as handle:
    tss_genes = {r["scenic_gene_id"] for r in csv.DictReader(handle, delimiter="\t")}

motifs = read_lines(final / "motifs_list.txt")
cb_paths = {p.stem: p for p in (final / "motifs_cb_format").glob("*.cb")}
annotations = read_tsv(final / "motif_annotations.tbl")
manifest = read_tsv(final / "motif_source_manifest.tsv")
equivalence = read_tsv(final / "source_motif_to_combined_motif.tsv")
source_relations = read_tsv(final / "source_motif_TF_relationships.tsv")
failures = []

# 1. ID 一致
annotation_motifs = {r["#motif_id"] for r in annotations}
manifest_motifs = {r["motif_id"] for r in manifest}
if not (motifs == set(cb_paths) == annotation_motifs == manifest_motifs):
    failures.append("motifs_list、.cb、annotations、manifest 的 motif ID 不一致")

# 2. 注释表
pairs = [(r["#motif_id"], r["gene_name"]) for r in annotations]
if len(pairs) != len(set(pairs)):
    failures.append("annotations 存在重复 motif–TF")
bad_tf = sorted({r["gene_name"] for r in annotations if not MSU7_PATTERN.match(r["gene_name"])})
if bad_tf:
    failures.append(f"非 LOC-Os TF：{bad_tf[:5]}")
identities = {r["orthologous_identity"] for r in annotations}
if not identities <= {"1.0", "0.5"}:
    failures.append(f"identity 取值异常：{identities}")
if {r["motif_similarity_qvalue"] for r in annotations} != {"0"}:
    failures.append("q 值不全为 0")

# 3. .cb 格式
for motif_id, path in cb_paths.items():
    header, rows, _ = read_prob(path)
    if header != f">{motif_id}" or not rows:
        failures.append(f".cb 表头或内容错误：{path}")
        continue
    for r in rows:
        if len(r) != 4 or not all(math.isfinite(x) and x >= 0 for x in r) \
                or not math.isclose(sum(r), 1000.0, abs_tol=0.002):
            failures.append(f".cb 数值或行和错误：{path}")
            break

# 4. 往返检查：来源矩阵 == 合并矩阵（正向或反向互补）
combined_prob = {m: read_prob(p)[2] for m, p in cb_paths.items()}
max_diff_seen = 0.0
max_tol_seen = 0.0
tol_members = 0
for r in equivalence:
    _, _, src = read_prob(Path(r["cb_file"]))
    target = combined_prob.get(r["combined_motif_id"])
    if target is None:
        failures.append(f"等价表指向不存在的合并 motif：{r['combined_motif_id']}")
        continue
    cand = src if r["orientation_to_canonical"] == "forward" else rc(src)
    if len(cand) != len(target):
        failures.append(f"长度不一致：{r['source_motif_id']}")
        continue
    d = max(abs(a - b) for x, y in zip(cand, target) for a, b in zip(x, y))
    # 选项 B 舍入容差合并的来源 motif 允许 < 1e-4；其余必须 ≤ 1e-6
    allowed = TOLERANCE + 1e-6 if r.get("merge_rule", "").startswith("tolerance") else TOL
    if r.get("merge_rule", "").startswith("tolerance"):
        tol_members += 1
        max_tol_seen = max(max_tol_seen, d)
    else:
        max_diff_seen = max(max_diff_seen, d)
    if d > allowed:
        failures.append(f"矩阵差超限：{r['source_motif_id']} 最大差 {d:g}（允许 {allowed:g}）")

# 5. 来源关系完整保留，identity 不下降
mapping = {(r["source_key"], r["source_motif_id"]): r["combined_motif_id"] for r in equivalence}
# 模块化后新增：每个配置的来源都要出现在追踪表里，追踪表里也不能有未配置的来源
configured = {s["key"] for s in motif_sources}
traced = {r["source_key"] for r in equivalence}
if traced != configured:
    failures.append(f"追踪表来源 {sorted(traced)} 与 config motif_sources {sorted(configured)} 不一致")
combined_identity = {(r["#motif_id"], r["gene_name"]): float(r["orthologous_identity"]) for r in annotations}
for r in source_relations:
    key = (r["source_key"], r["source_motif_id"])
    if mapping.get(key) != r["combined_motif_id"]:
        failures.append(f"来源关系映射错误：{key}")
        continue
    got = combined_identity.get((r["combined_motif_id"], r["gene_name"]))
    if got is None:
        failures.append(f"来源关系丢失：{key} {r['gene_name']}")
    elif got < float(r["orthologous_identity"]):
        failures.append(f"identity 下降：{key} {r['gene_name']}")

# 6. TF 列表
motif_tfs = read_lines(final / "motif_supported_TF_list.txt")
annotation_tfs = {r["gene_name"] for r in annotations}
candidate_tfs = read_lines(final / "all_candidate_TF_list.txt")
if motif_tfs != annotation_tfs:
    failures.append("motif_supported_TF_list 与 annotations 不一致")
if not annotation_tfs <= candidate_tfs:
    failures.append("候选 TF 未覆盖 motif TF")
missing_tss = sorted(candidate_tfs - tss_genes)
if missing_tss:
    failures.append(f"候选 TF 不在 TSS 集合：{missing_tss[:5]}（共 {len(missing_tss)}）")

cross = sum(len(r["source_databases"].split(";")) > 1 for r in manifest)
report = [
    "验证结果：" + ("通过" if not failures else "未通过"),
    f"最终 motif：{len(motifs)}；.cb：{len(cb_paths)}",
    f"最终 motif–TF：{len(annotations)}；identity 取值：{sorted(identities)}",
    f"最终 motif 支持 TF：{len(annotation_tfs)}；候选 TF：{len(candidate_tfs)}（全部在 TSS 集合）",
    f"跨数据库等价 motif 组：{cross}",
    f"被追踪的来源 motif：{len(equivalence)}；来源 motif–TF：{len(source_relations)}",
    f"来源矩阵 vs 合并矩阵最大逐格差：完全相同组 {max_diff_seen:.2e}（阈值 {TOL:g}）；"
    f"选项 B 容差合并 {tol_members} 个，最大 {max_tol_seen:.2e}（阈值 {tol_label(TOLERANCE)}）",
    "所有 .cb 行和约为 1000、表头与文件名一致：" + ("是" if not any(".cb" in f for f in failures) else "否"),
]
report += [f"失败：{f}" for f in failures[:50]]
(step_out / "validation_report.txt").write_text("\n".join(report) + "\n", encoding="utf-8")
print("\n".join(report))
if failures:
    sys.exit(1)
