"""第 61 步。只读 07、08 的 rice 结果。参数为新输出名，完成后先看 summary.tsv。"""
import csv
import math
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

if len(sys.argv) != 2 or not re.fullmatch("[A-Za-z0-9][A-Za-z0-9_-]*", sys.argv[1]):
    sys.exit("用法  61_prioritize.py rice")
out = Path("09_candidate_prioritization/v2/step61_ranking/ranking") / sys.argv[1]
if out.parent.is_symlink():
    sys.exit("ranking 目录不能为符号链接。")
if out.exists() or out.is_symlink():
    sys.exit(f"{out} 已存在，请直接复检或换新名称。")
val = Path("07_validation")
audit = Path("08_sample_audit")
NA = "NA"


def check(ok, message):
    if not ok:
        sys.exit("请核对 " + message)


def read(path, keys, n):
    with path.open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    ids = [tuple(r[k] for k in keys.split()) for r in rows]
    check(len(set(ids)) == len(rows) == n, f"{path} 的行数或重复主键")
    check(all(v not in (None, "", NA) for key in ids for v in key), f"{path} 的空主键")
    return rows


def write(name, rows):
    with (out / name).open("x", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def select(row, names):
    return {k: row[k] for k in names.split()}


# 57。为每个器官和合并后的细胞类型记录实际来源。旗叶有计数差额，不扣分。
flow = read(audit/"coverage/rice/flow.tsv", "sample", 16)
pairs = read(audit/"coverage/rice/replicates.tsv", "organ cell_type", 56)
members = defaultdict(list)
for r in pairs:
    check(r["samples_present"] == "2", "重复覆盖")
    cell = "Unknown" if r["is_unknown_cell_type"] == "True" else r["cell_type"]
    members["organ", r["organ"]].append(r)
    members["cell_type", cell].append(r)

check(len(members) == 39 and sum(int(x["step26"]) for x in flow) == 115395, "样本范围")
for x in flow:
    part = members["organ", x["organ"]]
    for field, total in [("n_cells_", "step26"), ("n_metacells_", "metacells")]:
        check(sum(int(r[field + x["replicate"]]) for r in part) == int(x[total]), x["sample"])
gap = {x["organ"] for x in flow if int(x["paper_minus_author"]) != 0}
check(gap == {"Flag_Leaf"} and sum(int(x["paper_minus_author"]) for x in flow) == 1169,
      "第 57 步论文与作者对象差额")

# 58–60。按完整 Regulon 名连接。原榜内每个组单列，不把同一条关系复制成多行。
variance = read(audit/"step58/review/rice/variance.tsv", "regulon", 140)
cross = read(audit/"step60/cross/rice/regulons.tsv", "regulon", 140)
top = read(audit/"step59/review/rice/top10.tsv", "grouping group regulon", 390)
model = {r["regulon"]: r for r in variance}
info = {r["regulon"]: r for r in cross}
edges = read(val/"integration/rice/all_edges.tsv", "TF target", 19424)
tf = {e["regulon"]: e["TF"] for e in edges}
check(tf.keys() == info.keys() == model.keys() and len(set(tf.values())) == 140,
      "四张表的 Regulon 集合")
check(all(e["TF"] != e["target"] and e["regulon"] == e["TF"] + "(+)" for e in edges),
      "自调控或 TF 与 Regulon 的对应")

main = "Rep1 Rep2 sample_equal type_equal no_flag known min3 combined".split()
contexts, counts = [], defaultdict(Counter)
slots = set()
for x in sorted(top, key=lambda r: (r["grouping"], r["group"], int(r["rank"]))):
    group = x["grouping"], x["group"]
    reg = x["regulon"]
    slot = group, int(x["rank"])
    check(reg in tf and group in members and slot not in slots and 1 <= slot[1] <= 10, "原榜位置")
    slots.add(slot)
    ranks = [int(x["rank_" + k]) for k in main if x["rank_" + k] != NA]
    kept = NA if len(ranks) < 8 else str(max(ranks) <= 10).upper()
    check(len(ranks) == int(x["n_available"]) and kept == x["kept10"]
          and all(1 <= rank <= 140 for rank in ranks), "第 59 步可比性 " + reg)
    counts[reg][kept] += 1
    part = members[group]
    organs = sorted({r["organ"] for r in part})
    context = dict(TF=tf[reg], **x)
    context.update(organs="|".join(organs), samples=sum(r["organ"] in organs for r in flow),
                   cells=sum(int(r["n_cells_Rep1"]) + int(r["n_cells_Rep2"]) for r in part),
                   metacells=sum(int(r["n_metacells_Rep1"]) + int(r["n_metacells_Rep2"]) for r in part),
                   includes_flag_leaf=int("Flag_Leaf" in organs))
    contexts.append(context)

for reg, row in info.items():
    yes, no, missing = (counts[reg][v] for v in ("TRUE", "FALSE", NA))
    total = yes + no
    pattern = ("all_comparable" if yes and not no else "mixed" if yes else "none_retained" if no
               else "unavailable" if missing else "not_listed")
    expected = [total + missing, total, missing, yes if total else NA, no if total else NA]
    fields = "n_top10 n_evaluable n_unavailable n_retained n_dropped".split()
    check([row[k] for k in fields] == list(map(str, expected)) and row["pattern"] == pattern
          and row["status"] == model[reg]["status"], "第 58–60 步交叉结果 " + reg)

# TF 层面的富集只作旁证。背景期望为 0 时倍数可能缺失，直接比较观测与期望。
tests = read(val/"enrichment/rice/permute/by_tf.tsv", "TF endpoint", 32)
bg = {r["TF"]: r for r in tests if r["endpoint"] == "P1"}

# 先按单条关系的结合证据分层。不同分母不按命中比例混排。
# 仅有区间的两类、未见相交与未做实验的两类，各自并列但保留不同原因。
other = {"SUMMIT_MULTI": 8, "SUMMIT_ONE": 9, "INTERVAL_ONLY": 10, "COLD_OVERLAP": 10,
         "NO_OVERLAP": 11, "NO_ASSAY": 11, "OUT_OF_SCOPE": 11}


def binding(e):
    grade, near = e["grade"], e["near50"] == "1"
    if grade == NA:
        return other[e["dap_status"]], e["dap_status"]
    check(grade in ("P1", "P2", "P3", "P4") and e["dap_status"] == "SUMMIT_MULTI"
          and near == (e["max_bp"] != NA and float(e["max_bp"]) <= 50), "峰对或位点")
    if grade == "P1" and near:
        grid = tuple(int(e[k]) for k in ("included", "evaluable", "hits"))
        if grid == (96, 96, 96):
            return 1, "P1_ALL_96"
        if grid == (96, 64, 64):
            return 2, "P1_LIMITED_64"
        return 2, "P1_NEAR50"
    if grade == "P1":
        return 3, "P1_OTHER"
    if grade == "P2":
        return (4, "P2_NEAR50") if near else (5, "P2_OTHER")
    return (6, "P3") if grade == "P3" else (7, "P4")


# A 所有可比组保留，B 部分保留，C 没有保留记录。C 的三种原因必须看 pattern。
suffix = {"all_comparable": "A", "mixed": "B", "none_retained": "C",
          "not_listed": "C", "unavailable": "C"}
ranked = []
for e in edges:
    reg, gene = e["regulon"], e["TF"]
    c, m = info[reg], model[reg]
    tier, reason = binding(e)
    flag = "OTHER" if tier <= 5 else NA
    if reason in ("P1_ALL_96", "P1_LIMITED_64"):
        flag = reason[3:]
    check(e["stability_flag"] == flag and math.isfinite(float(e["importance"])), "第 50 步 " + gene)
    b = bg.get(gene, {})
    q = b.get("q_BH", NA)
    check(q == e["tf_bg_p1_q_BH"], "第 47 步 " + gene)
    passed = NA if q == NA else int(float(q) < .05 and float(b["observed"]) > float(b["background_expected"]))
    band = f"{tier:02d}" + suffix[c["pattern"]]
    row = dict(review_order=0, priority=band, tf_rank=0, TF=gene, target=e["target"], regulon=reg,
               binding=reason, **select(c, "pattern n_retained n_evaluable n_unavailable status"),
               boundary=m["boundary"], tf_bg_p1_pass=passed, tf_pos_p1_pass=e["tf_pos_p1_pass"])
    row.update(select(e, "grade near50 fixed_near50 max_bp included evaluable hits stability_flag "
                         "match_status review_sequence importance in_gmt source dap_status chrom "
                         "motif_id site_start0 site_end0 site_strand supporting_gsms motif_grade"))
    ranked.append(row)

# 同档同 TF 内按峰顶距离、网络权重和靶基因编号排。跨 TF 轮流展示，不比较权重。
def within(r):
    distance = math.inf if r["max_bp"] == NA else float(r["max_bp"])
    return r["priority"], r["TF"], distance, -float(r["importance"]), r["target"]


by_tf, turns = defaultdict(list), Counter()
for row in sorted(ranked, key=within):
    gene = row["TF"]
    by_tf[gene].append(row)
    row["tf_rank"] = len(by_tf[gene])
    turns[row["priority"], gene] += 1
    row["turn"] = turns[row["priority"], gene]
ranked.sort(key=lambda r: (r["priority"], r["turn"], r["TF"]))
groups = defaultdict(list)
for i, row in enumerate(ranked, 1):
    row["review_order"] = i
    groups[row["priority"], row["binding"], row["pattern"]].append(row)
robust = [r for r in ranked if r["binding"] == "P1_ALL_96"]

# 每个 TF 一行首选及证据分母。没有可比 DAP-seq 的 TF 同样保留并标明原因。
leaders = []
for gene, rows in sorted(by_tf.items()):
    r = rows[0]
    reg = r["regulon"]
    z = dict(TF=gene, regulon=reg, first_target=r["target"], first_order=r["review_order"],
             priority=r["priority"], binding=r["binding"], edges=len(rows),
             assayed=sum(x["dap_status"] not in ("NO_ASSAY", "OUT_OF_SCOPE") for x in rows),
             supported=sum(x["grade"] != NA for x in rows), p1=sum(x["grade"] == "P1" for x in rows),
             robust=sum(x["binding"] == "P1_ALL_96" for x in rows))
    z.update(select(info[reg], "pattern n_top10 n_retained n_dropped n_evaluable n_unavailable status"))
    z.update(select(model[reg], "boundary sample positive_mc positive_pairs spearman centered_spearman known_ge3_spearman"))
    z.update(select(r, "tf_bg_p1_pass tf_pos_p1_pass"))
    # 分组名仅描述该 Regulon 的 RSS 去向，不能当作 TF 在该组结合单个靶基因的证据。
    for field, state in [("retained_groups", "TRUE"), ("dropped_groups", "FALSE"), ("unavailable_groups", NA)]:
        names = [x["grouping"] + "=" + x["group"] for x in contexts
                 if x["regulon"] == reg and x["kept10"] == state]
        z[field] = "|".join(names) or NA
    leaders.append(z)
leaders.sort(key=lambda r: r["first_order"])

summary = []
for (band, reason, pattern), rows in sorted(groups.items()):
    numbers = Counter(r["status"] for r in rows)
    summary.append(dict(priority=band, binding=reason, pattern=pattern, edges=len(rows),
                        TFs=len({r["TF"] for r in rows}), targets=len({r["target"] for r in rows}),
                        regular=numbers["REGULAR"], boundary=numbers["BOUNDARY"], constant=numbers["CONSTANT"]))

check(len(robust) == 187 and sum(x["binding"] == "P1_LIMITED_64" for x in ranked) == 4,
      "本批次第 50 步稳健和有限评估名单")
out.mkdir(parents=True)
write("ranked_edges.tsv", ranked)
write("robust.tsv", robust)
write("by_tf.tsv", leaders)
write("contexts.tsv", contexts)
write("summary.tsv", summary)
print("DONE  61  edges", len(ranked), "TFs", len(leaders), "robust", len(robust), "contexts", len(contexts))
print(out / "summary.tsv", out / "robust.tsv")
