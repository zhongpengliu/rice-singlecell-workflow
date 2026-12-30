"""64A。对齐候选关系、器官内细胞类型和队列检验，三种粒度分别保存。
在项目根目录运行 64a_integrate.py rice。完成后核对 evidence/rice 下三张表。
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

if len(sys.argv) != 2 or not re.fullmatch("[A-Za-z0-9][A-Za-z0-9_-]*", sys.argv[1]):
    sys.exit("用法  64a_integrate.py rice")
root = Path("09_candidate_prioritization/v2")
here = root/"step64_integration"
out = here/"evidence"/sys.argv[1]
if out.exists() or out.is_symlink() or out.parent.is_symlink() or here.is_symlink():
    sys.exit(f"{out} 已存在或指向链接，请复检已有结果或使用新的运行名。")


def require(ok, label):
    if not ok:
        sys.exit("请核对 " + label)


def save(frame, name):
    frame.to_csv(out/name, sep="\t", index=False, mode="x", na_rep="NA", float_format="%.12g")


s62 = root/"step62_expression_support"
s63 = root/"step63_robustness"
key = ["TF", "target"]
ids = ["review_order", "priority", *key]


def read(path):
    return pd.read_table(path, dtype=str, keep_default_na=False)


def align(ref, other, keys, label):
    # 按联合主键重排。重名字段必须一致，避免按行号拼接或静默覆盖。
    require(len(ref) == len(other) and not other.duplicated(keys).any(), label+" 行数或重复键")
    idx = pd.MultiIndex.from_frame(ref[keys])
    got = other.set_index(keys).reindex(idx).reset_index()
    require(not got.isna().any().any(), label+" 缺少主键")
    for name in ref.columns.intersection(got.columns):
        require(ref[name].equals(got[name]), label+" "+name)
    return got


# 61 是唯一展示顺序。两个 match_status 指代不同背景，分别命名。
x = read(root/"step61_ranking/ranking"/sys.argv[1]/"ranked_edges.tsv")
x = x.sort_values("review_order", key=lambda v: v.astype(int)).reset_index(drop=True)
focus = x.binding.eq("P1_ALL_96")
require(len(x) == 19424 and not x.duplicated(key).any() and x.TF.ne(x.target).all()
        and np.array_equal(x.review_order.astype(int), np.arange(1, 19425))
        and x.TF.nunique() == 140 and x.target.nunique() == 10554
        and x.regulon.eq(x.TF+"(+)").all(), "第 61 步主键、范围或顺序")
require(focus.sum() == 187 and focus.equals(x.stability_flag.eq("ALL_96"))
        and focus.equals(x.priority.isin(["01A", "01B"])), "第 61 步重点关系")
align(x[focus].reset_index(drop=True), read(root/"step61_ranking/ranking"/sys.argv[1]/"robust.tsv"), key, "61 重点")
cols = ids + "regulon tf_rank binding grade source dap_status match_status near50 fixed_near50 max_bp included evaluable hits stability_flag chrom site_start0 site_end0 site_strand supporting_gsms motif_id".split()
e = x[cols].rename(columns={"grade": "dap_grade", "match_status": "dap_match_status"})
# 原始网络里可有多条 motif 注释。只给第 48 步代表位点查相应的矩阵和 TF 配对。
motifs = read("02_database/motif_selection/selected_pairs.tsv")
require(not motifs.duplicated(["gene_id", "motif_id"]).any(), "第 20 步配对")
lookup = {(v.gene_id, v.motif_id): (v.grade, v.evidence_basis) for v in motifs.itertuples()}
links = []
for r in x.itertuples():
    if r.motif_id == "NA":
        links.append(("NA", "NA"))
    else:
        pair = lookup.get((r.TF, r.motif_id))
        require(pair and r.motif_id+":"+pair[0] in r.motif_grade.split(","), "代表位点与原网络配对")
        links.append(pair)
e["motif_link_grade"], e["motif_basis"] = zip(*links)
extra = "importance in_gmt review_sequence status boundary pattern n_retained n_evaluable n_unavailable tf_bg_p1_pass tf_pos_p1_pass".split()
e = e.join(x[extra].rename(columns={"status": "model_status"}))

# 网络表达、设置分母和方向冲突逐键对齐，不将匹配到参考解释成表达支持。
z = align(e[ids+["binding", "regulon", "model_status"]], read(s62/"review"/sys.argv[1]/"all_edges.tsv"), key, "62")
u = align(e[ids+["binding"]], read(s63/"sensitivity"/sys.argv[1]/"all_edges.tsv"), key, "63A")
for left, right in [("cell_type_comparable", "eligible_10"), ("cell_type_localized", "base_groups"),
                    ("cell_type_sensitivity", "strict_groups")]:
    require(z[left].equals(u[right]), "62 与 63A "+right)
e = e.join(z[["pearson", "spearman", "within_organ_r", "within_sample_r", "within_sample_type_r"]])
e = e.join(u.drop(columns=ids+["binding"]))
m = read(s63/"matching"/sys.argv[1]/"matches.tsv.gz")
m = align(e[ids+["binding"]], m[m.design == "MAIN10"], key, "63B MAIN10")
require(m.role.eq("focus").equals(focus) and m.eligible_groups.equals(e.eligible_10), "63B 角色或分母")
e = e.join(m[["role", "status", "block", "n_focus", "n_reference"]].add_prefix("expr_").rename(columns={"expr_status": "expr_match_status"}))
f = e[focus].reset_index(drop=True)
prior = align(u[focus].reset_index(drop=True), read(s63/"comparison"/sys.argv[1]/"robust.tsv"), key, "63C")
require(prior.match_status.equals(f.expr_match_status) and prior.block.equals(f.expr_block)
        and prior.n_reference.equals(f.expr_n_reference), "63C 主匹配")

# 只展开 187 条的 56 个原始类型。先剔除 62B 中的整器官行，再按四列匹配。
context = key+["organ", "cell_type"]
w = read(s63/"sensitivity"/sys.argv[1]/"robust_contexts.tsv")
w = w.sort_values(["review_order", "organ", "cell_type"],
                  key=lambda v: v.astype(int) if v.name == "review_order" else v).reset_index(drop=True)
require(len(w) == 187*56 and not w.duplicated(context).any()
        and w[ids].drop_duplicates().reset_index(drop=True).equals(f[ids])
        and w[["organ", "cell_type"]].drop_duplicates().shape[0] == 56, "63A 分组")
q = read(s62/"review"/sys.argv[1]/"robust_contexts.tsv")
q = align(w[ids+["organ", "cell_type"]], q[q.cell_type != "ALL"], context, "62B 分组")
raw = align(w[ids+["organ", "cell_type"]], read(s62/"cell_type"/sys.argv[1]/"robust.tsv"), context, "62A 两份样本")
require(w.base.equals(q.localized) and w.strict.equals(q.sensitivity), "组内原判据")
samples = [rep+"_"+k for rep in ("Rep1", "Rep2") for k in ("n_mc", "joint_n", "pearson", "spearman")]
groups = w.join(raw[samples]).join(q[["paired", "rss_organ", "rss_type"]])
for col, total in [("base", "base_groups"), ("strict", "strict_groups"), ("opposite", "opposite_groups"),
                   ("strong_opposite", "strong_opposite_groups")]:
    n = w[col].eq("1").groupby(w.review_order, sort=False).sum()
    require(np.array_equal(n.loc[f.review_order], f[total].astype(int)), "组别汇总 "+col)
require(set(w.loc[w.settings_hit == "27", "review_order"]) == set(f.loc[f.all_27 == "1", "review_order"]),
        "27 项全满足的具体类型")

# 队列检验只保留在单独一张表，不给单条关系分配 P 值。
test = read(s63/"permutation"/sys.argv[1]/"tests.tsv")
effects = read(s63/"comparison"/sys.argv[1]/"contrasts.tsv")
keys = ["design", "setting", "weighting"]
effects = effects[effects.setting.isin(["BASE", "M10_R30_D10"])]
require(len(test) == 16 and not test.duplicated(keys).any(), "63D 比较范围")
stats = align(test[keys+["n_tf", "n_focus", "n_ref"]], effects, keys, "63C 和 63D")
require(np.allclose(stats.diff_pp.astype(float), test.diff_pp.astype(float), rtol=0, atol=2e-8), "63D 差值")
tests = stats[keys+["n_tf", "n_focus", "n_ref", "focus_pct", "ref_pct", "diff_pp"]]
tests = tests.join(test[["blocks", "permutations", "null_lo_pp", "null_hi_pp", "p_two_sided", "p_holm"]])

out.mkdir(parents=True)
save(e, "all_edges.tsv")
save(groups, "robust_contexts.tsv")
save(tests, "cohort_tests.tsv")
print("DONE 64A", len(e), "edges", len(f), "focus", len(groups), "contexts", len(tests), "tests", out)
