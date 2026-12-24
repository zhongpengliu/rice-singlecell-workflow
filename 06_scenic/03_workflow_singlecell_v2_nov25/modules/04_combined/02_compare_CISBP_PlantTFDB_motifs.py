#!/usr/bin/env python3
"""04-2：比较所有来源的矩阵（含反向互补），把数值完全相同的矩阵合并成一个等价组；
再按用户决定（选项 B）把只差舍入的低优先级 motif 并入高优先级来源（当前 = PlantTFDB 并入 CIS-BP）；
剩余近似重复只记录。

模块化改造：来源列表和优先级（rank）来自 config.yaml 的 motif_sources；数值参数来自
parameters.combined（缺省 = 当前主流程：8 位、容差 1e-4、近似阈值 0.02）。只有 2 个来源时
（CIS-BP rank 1、PlantTFDB rank 2）结果与作业 77502 完全相同。

输入（config.yaml）：outputs.combined_sources。
输出（config.yaml）：outputs.combined_matrices；查看 02_summary.txt、02_equivalent_groups.tsv、
                    02_near_duplicate_scenario.tsv。

保持旧版规则（已审查）：
- 每行归一化为概率后四舍五入到 8 位小数再比较；正向和反向互补取字典序较小者作为标准方向。
  数值完全相同 → Cluster-Buster 打分完全相同 → 排序库里是两列一模一样的数据，
  所以合并“完全相同”的矩阵不损失任何信息（motif–TF 注释全部保留到合并后的 motif 上）。
- 合并后 motif ID = RiceCombined_ + 标准矩阵 SHA-256 前 16 位；出现碰撞立即停止。

v2 新增（只记录）：
- 不同舍入精度（6/5/4 位）下的分组数，说明“完全相同”的判定对精度不敏感；
- 近似重复情景：低优先级 motif（当前 = PlantTFDB）没有被完全合并，但它注释的每个 TF 在高优先级来源（CIS-BP）中都有
  一个几乎相同的 motif（双链滑动对齐，平均绝对差 < 0.02）。列出如果去掉这些 motif，
  会少多少 motif / 注释、影响哪些 TF、有没有 TF 因此失去全部 motif 或证据等级下降。
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_utils import load_config, new_output_dir
from motif_sources import load_motif_sources, combined_params, tol_label

cfg = load_config()
motif_sources = load_motif_sources(cfg)
params = combined_params(cfg)
step_out = new_output_dir(cfg["outputs"]["combined_matrices"])

import csv
import hashlib
import math
from collections import defaultdict, Counter

ROUND_DIGITS = params["round_digits"]
OUTPUT_SCALE = 1000.0
NEAR_THRESHOLD = params["near_threshold"]
RANK = {s["key"]: s["rank"] for s in motif_sources}  # 来源键 → 优先级（1 最高）
TAG = {
    s["key"]: s["tag"] for s in motif_sources
}  # 来源键 → merge_rule 里的短名（CISBP）
LABEL = {s["key"]: s["label"] for s in motif_sources}
TOP_RANK = min(RANK.values())


def read_cb_prob(path):
    """读取 .cb，返回逐行归一化后的概率矩阵（未舍入）。"""
    lines = path.read_text(encoding="utf-8-sig").splitlines()
    if not lines or not lines[0].startswith(">"):
        raise ValueError(f".cb 缺少 >motif 表头：{path}")
    matrix = []
    for n, text in enumerate(lines[1:], start=2):
        if not text.strip():
            continue
        values = [float(v) for v in text.split()]
        if len(values) != 4 or not all(math.isfinite(v) and v >= 0 for v in values):
            raise ValueError(f"{path}:{n} 不是 4 列非负数")
        total = sum(values)
        if total <= 0:
            raise ValueError(f"{path}:{n} 行总和为 0")
        matrix.append(tuple(v / total for v in values))
    if not matrix:
        raise ValueError(f".cb 没有矩阵位置：{path}")
    return tuple(matrix)


def rounded(matrix, digits):
    return tuple(tuple(round(v, digits) for v in row) for row in matrix)


def reverse_complement(matrix):
    """位置反转，A/C/G/T → T/G/C/A。"""
    return tuple((r[3], r[2], r[1], r[0]) for r in reversed(matrix))


def serialize(matrix, digits):
    return "|".join(",".join(f"{v:.{digits}f}" for v in row) for row in matrix)


def canonical(matrix, digits):
    fwd = rounded(matrix, digits)
    rev = reverse_complement(fwd)
    f_text, r_text = serialize(fwd, digits), serialize(rev, digits)
    return (
        (fwd, "forward", f_text)
        if f_text <= r_text
        else (rev, "reverse_complement", r_text)
    )


def mean_abs_distance(a, b):
    """双链、无缺口滑动对齐的最小平均绝对差（与 03 的重叠审计相同）。"""
    best = float("inf")
    need = max(5, min(len(a), len(b)) - 2)
    for bb in (b, reverse_complement(b)):
        for off in range(-(len(bb) - 1), len(a)):
            pairs = [
                (a[i], bb[i - off]) for i in range(len(a)) if 0 <= i - off < len(bb)
            ]
            if len(pairs) < need:
                continue
            d = sum(abs(x - y) for p, q in pairs for x, y in zip(p, q)) / (
                4 * len(pairs)
            )
            best = min(best, d)
    return best


sources_dir = Path(cfg["outputs"]["combined_sources"])
inventory_file = sources_dir / "01_source_motif_inventory.tsv"
annotations_file = sources_dir / "01_source_annotations.tsv"
for path in (inventory_file, annotations_file):
    if not path.is_file():
        raise FileNotFoundError(f"请先运行 04-1：{path}")

with inventory_file.open(newline="", encoding="utf-8-sig") as handle:
    inventory = list(csv.DictReader(handle, delimiter="\t"))
with annotations_file.open(newline="", encoding="utf-8-sig") as handle:
    annotations = list(csv.DictReader(handle, delimiter="\t"))

unknown = sorted({r["source_key"] for r in inventory} - set(RANK))
if unknown:
    raise ValueError(
        f"04-1 结果里的来源不在 config motif_sources 中：{unknown}（请重跑 04-1）"
    )
raw = {
    (r["source_key"], r["source_motif_id"]): read_cb_prob(Path(r["cb_file"]))
    for r in inventory
}


# ============================================================
# 1. 完全相同矩阵分组（旧规则，8 位小数）
# ============================================================

groups = defaultdict(list)
canonical_matrices = {}
for row in inventory:
    key = (row["source_key"], row["source_motif_id"])
    matrix, orientation, text = canonical(raw[key], ROUND_DIGITS)
    fingerprint = hashlib.sha256(text.encode()).hexdigest()
    combined_id = f"RiceCombined_{fingerprint[:16]}"
    groups[combined_id].append(
        {**row, "orientation": orientation, "fingerprint": fingerprint}
    )
    canonical_matrices[combined_id] = matrix

for combined_id, rows in groups.items():
    if len({r["fingerprint"] for r in rows}) != 1:
        raise RuntimeError(f"combined ID hash 碰撞：{combined_id}")

for rows in groups.values():
    for r in rows:
        r["merge_rule"] = "exact_8dp"
        r["max_cell_diff_to_representative"] = 0.0


# ============================================================
# 1b. v2 用户决定（选项 B）：只差舍入的低优先级 motif 并入高优先级来源的 motif
# ============================================================
# 一般规则（按 rank）：一个等价组 G，组内最高优先级 = r_G。如果 r_G 不是最高优先级，
# 对 G 的每个 motif m，在 rank < r_G 的来源里找 motif t：
#   (1) 与 m 注释到同一个 TF，(2) 长度相同，(3) 正向或反向互补后逐格差都 < 容差（1e-4），
#   (4) m 与 t 所在组的代表矩阵逐格差也 < 容差（防止多来源时“链式”合并越走越远）。
# 满足时把 m 并入 t 当前所在的等价组。
# 代表矩阵：沿用 t 所在组的矩阵（高优先级来源；当前就是 CIS-BP，原始 PWM 小数位更多，
#   PlantTFDB 的 MEME 只有 6 位），所以合并后的 .cb 和 ID 与 t 那一组完全相同，只是多挂了注释。
# 注释不丢：m 的每条 motif–TF 关系都转到合并 motif 上（03 里 identity 取最大、q 取最小）。
# 多个候选：取逐格差最小者，再按 (rank, ID) 排序，保证结果可重复。
# 组按 (r_G, ID) 顺序处理，高优先级的组先定位置；只有 2 个来源时与 77502 的逐步顺序完全相同。
TOLERANCE = params["tolerance"]
n_exact_groups = len(groups)


def max_cell_diff(a, b):
    if len(a) != len(b):
        return float("inf")
    return max(abs(x - y) for p, q in zip(a, b) for x, y in zip(p, q))


tfs_of = defaultdict(set)
for r in annotations:
    tfs_of[(r["source_key"], r["source_motif_id"])].add(r["gene_name"])
motifs_by_tf = defaultdict(set)  # TF → {(来源, motif)}，所有来源
for (src, mid), tfs in tfs_of.items():
    for tf in tfs:
        motifs_by_tf[tf].add((src, mid))
group_of = {
    (r["source_key"], r["source_motif_id"]): cid
    for cid, rows in groups.items()
    for r in rows
}
tolerance_merges = []


def group_rank(cid):
    return min(RANK[r["source_key"]] for r in groups[cid])


for cid in (
    sorted(groups, key=lambda c: (group_rank(c), c))
    if cfg["parameters"]["combined"]["merge_mode"] == "tolerance"
    else []
):
    if cid not in groups:
        continue
    rows = groups[cid]
    r_g = group_rank(cid)
    if r_g == TOP_RANK:
        continue  # 组里已有最高优先级来源（例如 CIS-BP 完全相同已合并）的组不动
    for r in list(rows):
        key = (r["source_key"], r["source_motif_id"])
        best = None
        for tf in sorted(tfs_of[key]):
            for cand in sorted(
                motifs_by_tf.get(tf, ()), key=lambda k: (RANK[k[0]], k[1])
            ):
                if RANK[cand[0]] >= r_g:
                    continue  # 只并入比本组所有成员优先级都高的来源
                d = max_cell_diff(raw[key], raw[cand])
                d = min(d, max_cell_diff(reverse_complement(raw[key]), raw[cand]))
                if d < TOLERANCE and (
                    best is None or (d, RANK[cand[0]], cand[1]) < best[:3]
                ):
                    best = (d, RANK[cand[0]], cand[1], cand)
        if best is None:
            continue
        target = group_of[best[3]]
        rep = canonical_matrices[target]
        fwd = max_cell_diff(rounded(raw[key], ROUND_DIGITS), rep)
        rev = max_cell_diff(reverse_complement(rounded(raw[key], ROUND_DIGITS)), rep)
        if min(fwd, rev) >= TOLERANCE:
            continue  # 条件 (4)：与代表矩阵差太大，不合并（只有多来源链式时可能发生）
        r["orientation"] = "forward" if fwd <= rev else "reverse_complement"
        r["fingerprint"] = groups[target][0]["fingerprint"]
        r["merge_rule"] = f"tolerance_{tol_label(TOLERANCE)}_into_{TAG[best[3][0]]}"
        r["max_cell_diff_to_representative"] = min(fwd, rev)
        groups[target].append(r)
        group_of[key] = target
        rows.remove(r)
        tolerance_merges.append(
            (r["source_motif_id"], best[3][1], target, best[0], best[3][0])
        )
    if not rows:
        del groups[cid]
        del canonical_matrices[cid]

source_to_combined = {}
equivalence_rows = []
for combined_id in sorted(groups):
    for r in sorted(
        groups[combined_id], key=lambda x: (x["source_key"], x["source_motif_id"])
    ):
        source_to_combined[(r["source_key"], r["source_motif_id"])] = combined_id
        equivalence_rows.append(
            {
                "combined_motif_id": combined_id,
                "matrix_fingerprint": r["fingerprint"],
                "source_key": r["source_key"],
                "source_motif_id": r["source_motif_id"],
                "orientation_to_canonical": r["orientation"],
                "cb_file": r["cb_file"],
                "TF_count": r["TF_count"],
                "merge_rule": r["merge_rule"],
                "max_cell_diff_to_representative": f"{r['max_cell_diff_to_representative']:.2e}",
            }
        )

with (step_out / "02_tolerance_merges.tsv").open(
    "w", newline="", encoding="utf-8"
) as handle:
    writer = csv.writer(handle, delimiter="\t")
    # 列名改为通用：merged_motif_id（被并入者）、representative_source / representative_motif（代表）
    writer.writerow(
        [
            "merged_motif_id",
            "representative_motif",
            "combined_motif_id",
            "max_cell_diff",
            "representative_source",
        ]
    )
    for row in tolerance_merges:
        writer.writerow([row[0], row[1], row[2], f"{row[3]:.2e}", row[4]])

with (step_out / "02_motif_equivalence.tsv").open(
    "w", newline="", encoding="utf-8"
) as handle:
    writer = csv.DictWriter(
        handle, fieldnames=list(equivalence_rows[0]), delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(equivalence_rows)

with (step_out / "02_combined_matrices.tsv").open(
    "w", newline="", encoding="utf-8"
) as handle:
    writer = csv.DictWriter(
        handle,
        fieldnames=["combined_motif_id", "position", "A", "C", "G", "T"],
        delimiter="\t",
    )
    writer.writeheader()
    for combined_id in sorted(canonical_matrices):
        for position, row in enumerate(canonical_matrices[combined_id], start=1):
            values = [v / sum(row) * OUTPUT_SCALE for v in row]
            writer.writerow(
                {
                    "combined_motif_id": combined_id,
                    "position": position,
                    **{b: f"{v:.6f}" for b, v in zip("ACGT", values)},
                }
            )

group_rows = []
group_type = Counter()
for combined_id, rows in sorted(groups.items()):
    srcs = sorted({r["source_key"] for r in rows})
    if len(rows) > 1:
        group_type["cross_database" if len(srcs) > 1 else f"within_{srcs[0]}"] += 1
    group_rows.append(
        {
            "combined_motif_id": combined_id,
            "source_motif_count": len(rows),
            "source_databases": ";".join(srcs),
            "source_motif_ids": ";".join(sorted(r["source_motif_id"] for r in rows)),
            "cross_database_equivalent": "yes" if len(srcs) > 1 else "no",
        }
    )
with (step_out / "02_equivalent_groups.tsv").open(
    "w", newline="", encoding="utf-8"
) as handle:
    writer = csv.DictWriter(handle, fieldnames=list(group_rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(group_rows)


# ============================================================
# 2. 舍入精度敏感性（只记录）
# ============================================================

sensitivity = []
for digits in (6, 5, 4):
    keys = {canonical(m, digits)[2] for m in raw.values()}
    sensitivity.append(
        f"  {digits} 位小数：{len(keys)} 个唯一矩阵（只按 8 位完全相同为 {n_exact_groups}）"
    )


# ============================================================
# 3. 近似重复情景（只记录，不删除）
# ============================================================

# 一般化：非最高优先级来源的 motif，与 rank 更高（数字更小）的来源中同一 TF 的 motif 比较。
tfs_by_source_motif = defaultdict(list)  # (source, motif) -> [(TF, identity)]
motifs_identity_by_tf = defaultdict(list)  # TF -> [((source, motif), identity)]
for r in annotations:
    tfs_by_source_motif[(r["source_key"], r["source_motif_id"])].append(
        (r["gene_name"], float(r["orthologous_identity"]))
    )
    motifs_identity_by_tf[r["gene_name"]].append(
        ((r["source_key"], r["source_motif_id"]), float(r["orthologous_identity"]))
    )

cross_ids = {
    cid for cid, rows in groups.items() if len({r["source_key"] for r in rows}) > 1
}
scenario_rows = []
for row in inventory:
    if RANK[row["source_key"]] == TOP_RANK:
        continue
    key = (row["source_key"], row["source_motif_id"])
    combined_id = source_to_combined[key]
    if combined_id in cross_ids:
        continue  # 已与 CIS-BP 完全相同并合并，不属于近似重复情景
    per_tf = []
    for tf, identity in tfs_by_source_motif[key]:
        best = (float("inf"), "None", float("nan"))
        for cand, cis_identity in motifs_identity_by_tf.get(tf, []):
            if RANK[cand[0]] >= RANK[row["source_key"]]:
                continue
            d = mean_abs_distance(raw[key], raw[cand])
            if d < best[0]:
                best = (d, cand[1], cis_identity)
        per_tf.append((tf, identity, best))
    droppable = all(b[0] < NEAR_THRESHOLD for _, _, b in per_tf)
    for tf, identity, (d, cis_id, cis_identity) in per_tf:
        scenario_rows.append(
            {
                "motif_id": row["source_motif_id"],
                "source_key": row["source_key"],
                "combined_motif_id": combined_id,
                "gene_name": tf,
                "own_identity": identity,
                "best_higher_rank_motif_same_TF": cis_id,
                "best_higher_rank_identity": cis_identity,
                "mean_abs_diff": "NA" if cis_id == "None" else f"{d:.4f}",
                "would_drop_in_dedup_scenario": "yes" if droppable else "no",
            }
        )

with (step_out / "02_near_duplicate_scenario.tsv").open(
    "w", newline="", encoding="utf-8"
) as handle:
    # 列名一般化（77502 为 plant_motif_id / plant_identity / best_CISBP_*），内容相同
    fields = [
        "motif_id",
        "source_key",
        "combined_motif_id",
        "gene_name",
        "own_identity",
        "best_higher_rank_motif_same_TF",
        "best_higher_rank_identity",
        "mean_abs_diff",
        "would_drop_in_dedup_scenario",
    ]
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(scenario_rows)

drop_rows = [r for r in scenario_rows if r["would_drop_in_dedup_scenario"] == "yes"]
drop_motifs = {(r["source_key"], r["motif_id"]) for r in drop_rows}
drop_combined = {r["combined_motif_id"] for r in drop_rows}
# 去重后每个 TF 剩余的 motif 与最高证据等级
tf_motifs_before = defaultdict(set)
tf_best_identity_before = defaultdict(float)
tf_best_identity_after = defaultdict(float)
for r in annotations:
    cid = source_to_combined[(r["source_key"], r["source_motif_id"])]
    tf, identity = r["gene_name"], float(r["orthologous_identity"])
    tf_motifs_before[tf].add(cid)
    tf_best_identity_before[tf] = max(tf_best_identity_before[tf], identity)
    if cid not in drop_combined:
        tf_best_identity_after[tf] = max(tf_best_identity_after[tf], identity)
tfs_affected = {r["gene_name"] for r in drop_rows}
tfs_lose_all = sorted(
    tf for tf in tfs_affected if not (tf_motifs_before[tf] - drop_combined)
)
tfs_downgraded = sorted(
    tf
    for tf in tfs_affected
    if tf_best_identity_after.get(tf, 0) < tf_best_identity_before[tf]
)

summary = [
    f"输入 motif 文件：{len(inventory)}",
    f"merge_mode={cfg['parameters']['combined']['merge_mode']}（exact时未执行容差）",
    f"合并后唯一 motif（容差是否执行以 merge_mode 为准）：{len(groups)}",
    f"其中只按 8 位完全相同合并时：{n_exact_groups}",
    f"选项 B：只差舍入（逐格差 < {TOLERANCE:g}，同一 TF）并入高优先级来源的 motif：{len(tolerance_merges)}",
    *[
        f"  并入 {LABEL[k]}：{n}"
        for k, n in sorted(
            Counter(m[4] for m in tolerance_merges).items(), key=lambda kv: RANK[kv[0]]
        )
    ],
    f"减少的重复矩阵文件：{len(inventory) - len(groups)}",
    f"跨来源（≥2 个数据库）的等价矩阵组：{group_type['cross_database']}",
    *[
        f"仅 {s['label']} 内部重复的矩阵组：{group_type['within_' + s['key']]}"
        for s in motif_sources
    ],
    "反向互补矩阵作为同一 DNA 识别模型：是",
    "motif–TF 关系在本步未删除：是",
    "舍入精度敏感性（只记录）：",
    *sensitivity,
    "来源优先级（rank 小者为代表矩阵）："
    + "；".join(
        f"{s['label']}={s['rank']}"
        for s in sorted(motif_sources, key=lambda x: x["rank"])
    ),
    f"选项 B 之后剩余的近似重复（平均绝对差 < {NEAR_THRESHOLD}，同一 TF，只记录不执行）：",
    f"  未与高优先级来源合并的低优先级 motif：{len({(r['source_key'], r['motif_id']) for r in scenario_rows})}",
    f"  情景中会去掉的 motif：{len(drop_motifs)}（合并后 motif {len(groups)} → {len(groups) - len(drop_combined)}）",
    f"  会去掉的 motif–TF 注释：{len(drop_rows)}",
    f"  受影响 TF：{len(tfs_affected)}",
    f"  因此失去全部 motif 的 TF：{len(tfs_lose_all)} {','.join(tfs_lose_all)}",
    f"  兼容identity最大值下降的 TF（非证据等级）：{len(tfs_downgraded)} {','.join(tfs_downgraded)}",
]
(step_out / "02_summary.txt").write_text("\n".join(summary) + "\n", encoding="utf-8")
print("\n".join(summary))
