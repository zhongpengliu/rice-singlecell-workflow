"""64B。给全量关系分档，另列 187 条重点关系的查阅依据，不改原有排序。
项目根目录运行 64b_grade.py rice。先看 graded/rice/summary.tsv 和 review.tsv。
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

if len(sys.argv) != 2 or not re.fullmatch("[A-Za-z0-9][A-Za-z0-9_-]*", sys.argv[1]):
    sys.exit("用法  64b_grade.py rice")
root = Path("09_candidate_prioritization/v2")
here = root/"step64_integration"
out = here/"graded"/sys.argv[1]
if out.exists() or out.is_symlink() or out.parent.is_symlink() or here.is_symlink():
    sys.exit(f"{out} 已存在或指向链接，请复检已有结果或使用新的运行名。")


def require(ok, label):
    if not ok:
        sys.exit("请核对 " + label)


def save(frame, name):
    frame.to_csv(out/name, sep="\t", index=False, mode="x", na_rep="NA", float_format="%.12g")


source = here/"evidence"/sys.argv[1]
x = pd.read_table(source/"all_edges.tsv", low_memory=False)
d = pd.read_table(source/"robust_contexts.tsv", low_memory=False)
ids = ["review_order", "priority", "TF", "target"]
focus = x.binding.eq("P1_ALL_96")
require(len(x) == 19424 and not x.duplicated(["TF", "target"]).any()
        and np.array_equal(x.review_order, np.arange(1, 19425)) and focus.sum() == 187
        and focus.equals(x.expr_role.eq("focus")) and focus.equals(x.priority.isin(["01A", "01B"])),
        "候选主键或重点名单")
require(len(d) == 10472 and not d.duplicated(["TF", "target", "organ", "cell_type"]).any()
        and d[ids].drop_duplicates().reset_index(drop=True).equals(x.loc[focus, ids].reset_index(drop=True))
        and d.groupby("review_order").size().eq(56).all(), "重点分组")

# 重点关系按表达支持分档。其余关系保留结合类别，表达层另列。
can = x.eligible_10.gt(0)
base, strict = x.base_groups.gt(0), x.strict_groups.gt(0)
full = x.all_27.eq(1)
require((x.strict_groups <= x.base_groups).all() and (x.base_groups <= x.eligible_10).all()
        and (x.strong_opposite_groups <= x.opposite_groups).all()
        and x.settings_tested.gt(0).equals(can) and x.settings_hit.notna().equals(can)
        and x.all_27.notna().equals(x.settings_tested.eq(27))
        and full.equals(x.settings_hit.eq(27)) and not (full & ~strict).any(), "表达支持层次")
expr = np.select([~can, full, strict, base], ["UNAVAILABLE", "ALL_27", "STRICT", "BASE_ONLY"],
                 default="NO_HIT")
ref = {"P1_LIMITED_64": "REF_P1", "P1_NEAR50": "REF_P1", "P1_OTHER": "REF_P1",
       "P2_NEAR50": "REF_P2", "P2_OTHER": "REF_P2", "P3": "REF_P34", "P4": "REF_P34",
       "SUMMIT_MULTI": "REF_PEAK", "SUMMIT_ONE": "REF_PEAK", "INTERVAL_ONLY": "REF_PEAK",
       "COLD_OVERLAP": "REF_PEAK", "NO_OVERLAP": "REF_NO_OVERLAP", "NO_ASSAY": "REF_NO_ASSAY",
       "OUT_OF_SCOPE": "REF_OUT_OF_SCOPE"}
grade = x.binding.map(ref)
grade.loc[focus] = np.select([~can[focus], full[focus], strict[focus], base[focus]],
                             ["GU", "G1", "G2", "G3"], default="G4")
require(grade.notna().all(), "未识别的结合类型")

# 匹配覆盖和强反向为两项独立的核查信息。缺少参考时不改变表达档位。
matched = x.expr_match_status.eq("MATCHED")
conflict = x.strong_opposite_groups.gt(0)
require(x.expr_match_status[focus].isin(["MATCHED", "NO_REFERENCE", "UNAVAILABLE"]).all()
        and x.expr_match_status[focus].eq("UNAVAILABLE").equals(~can[focus]), "重点表达背景")
check = np.select([~focus, ~can, matched & conflict, matched, conflict],
                  ["REFERENCE", "UNAVAILABLE", "MATCHED_STRONG", "MATCHED_NO_STRONG", "NO_REF_STRONG"],
                  default="NO_REF_NO_STRONG")
cols = ("binding dap_grade dap_match_status expr_match_status model_status pattern tf_bg_p1_pass "
        "tf_pos_p1_pass motif_link_grade motif_basis review_sequence eligible_10 base_groups "
        "strict_groups settings_tested settings_hit all_27 opposite_groups strong_opposite_groups").split()
outcomes = x[ids].assign(final_grade=grade, expression_level=expr, review_flag=check).join(x[cols])

# 限定同一条关系、同一器官、同一原始类型。不可将不同组的信号拼在一起。
strict_row = d.strict.eq(1)
full_row = d.settings_hit.eq(27)
opposite = d.strong_opposite.eq(1)
rss = strict_row & d.rss_organ.eq("KEPT") & d.rss_type.eq("KEPT")
labels = d.organ+"="+d.cell_type
r = outcomes[focus].join(x[["tf_rank", "n_retained", "n_evaluable", "n_unavailable", "boundary",
                           "expr_block", "expr_n_reference", "motif_id", "max_bp", "supporting_gsms"]])
for test, name, denom in [(strict_row, "strict_types", "eligible_10"), (full_row, "all_27_types", "eligible_20"),
                          (rss, "strict_rss_types", "eligible_10"), (opposite, "strong_opposite_types", "eligible_10")]:
    names = labels[test].groupby(d.review_order[test]).agg("|".join)
    r[name] = r.review_order.map(names).fillna("NONE").where(x.loc[focus, denom].gt(0))
for flag, field in [(strict_row, "strict_groups"), (opposite, "strong_opposite_groups")]:
    nr = flag.groupby(d.review_order).sum()
    require(np.array_equal(nr.loc[r.review_order], r[field]), field)
require(set(d.review_order[full_row]) == set(x.review_order[focus & full]), "全部 27 项对应分组")
r["rss_strict"] = r.review_order.isin(d.review_order[rss]).astype(int).where(can[focus])
r["rss_all_27"] = r.review_order.isin(d.review_order[rss & full_row]).astype(int).where(x.eligible_20[focus] > 0)
r["path"] = np.select([r.all_27.eq(1) & r.rss_strict.eq(1), r.all_27.eq(1), r.rss_strict.eq(1)],
                      ["BOTH", "PARAMETER", "RSS"], default="NONE")
r["first_review"] = (r.path.ne("NONE") & r.review_flag.eq("MATCHED_NO_STRONG")).astype(int)
short = ids + ("final_grade path first_review review_flag expr_n_reference model_status tf_bg_p1_pass "
               "tf_pos_p1_pass motif_basis all_27_types strict_rss_types strong_opposite_types").split()
review = r.loc[r.path != "NONE", short]

context = d[strict_row].copy()
context["all_27_here"] = full_row[strict_row].astype(int)
context["rss_both_kept"] = rss[strict_row].astype(int)
pairs = pd.MultiIndex.from_frame(d[["review_order", "organ"]])
context["strong_in_same_organ"] = pairs[strict_row].isin(pairs[opposite]).astype(int)
context = context.merge(r[["review_order", "final_grade", "review_flag"]], on="review_order",
                        validate="many_to_one", sort=False)

# 全集按最终档位汇总。TF 表保留全部 140 个 TF，重点名单之外的 TF 计数为 0。
summary = outcomes.groupby("final_grade", sort=False).agg(
    edges=("TF", "size"), TFs=("TF", "nunique"), targets=("target", "nunique"),
    comparable=("eligible_10", lambda v: (v > 0).sum()), base=("base_groups", lambda v: (v > 0).sum()),
    strict=("strict_groups", lambda v: (v > 0).sum()), all_27=("all_27", "sum"),
    strong_opposite=("strong_opposite_groups", lambda v: (v > 0).sum())).sort_index()
by_tf = x.groupby("TF").size().to_frame("edges")
by_tf["focus"] = r.groupby("TF").size()
for label in ["G1", "G2", "G3", "G4", "GU"]:
    by_tf[label] = r.final_grade.eq(label).groupby(r.TF).sum()
by_tf["matched_focus"] = r.expr_match_status.eq("MATCHED").groupby(r.TF).sum()
by_tf["strong_opposite"] = r.strong_opposite_groups.gt(0).groupby(r.TF).sum()
by_tf["strict_rss"] = r.rss_strict.eq(1).groupby(r.TF).sum()
by_tf["first_review"] = r.groupby("TF").first_review.sum()
by_group = d[["organ", "cell_type"]].assign(comparable=d.base.notna(), base=d.base.eq(1), strict=strict_row,
                      all_27=full_row, strict_rss=rss, strong_opposite=opposite)
by_group = by_group.groupby(["organ", "cell_type"]).sum().astype(int)
require(summary.edges.sum() == len(x) and len(by_group) == 56 and len(r) == 187, "三个汇总分母")

out.mkdir(parents=True)
save(outcomes, "all_edges.tsv")
save(r, "robust.tsv")
save(review, "review.tsv")
save(context, "strict_contexts.tsv")
save(summary.reset_index(), "summary.tsv")
save(by_tf.fillna(0).astype(int).reset_index(), "by_tf.tsv")
save(by_group.reset_index(), "by_group.tsv")
print("DONE 64B", len(outcomes), "edges", len(r), "focus", len(review), "review paths",
      r.first_review.sum(), "first review", out)
