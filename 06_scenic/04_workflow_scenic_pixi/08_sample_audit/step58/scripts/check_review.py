"""58D 独立复检。按 Regulon 键关联原表，核对汇总、警告和敏感性分析。"""
from pathlib import Path
import re
import sys

import numpy as np
import pandas as pd

if len(sys.argv) != 2 or not re.fullmatch(r"[A-Za-z0-9_-]+", sys.argv[1]):
    sys.exit("用法 check_review.py 运行名")
root = Path("08_sample_audit/step58")
run = sys.argv[1]
out = root / "review" / run
old = pd.read_table("06_downstream/variance/rice/variance.tsv", index_col="regulon")
pair = pd.read_table(root / "pairs" / run / "regulons.tsv", index_col="regulon")
bd = pd.read_table(root / "boundary" / run / "boundary.tsv", index_col="regulon")
fits = pd.concat([pd.read_table(root / "fits" / d / run / "fits.tsv")
                  for d in ["labels", "samples", "nested", "no_flag"]], ignore_index=True)
assert len(fits) == 840 and len(old) == 140 and old.index.is_unique
assert not fits.duplicated(["design", "method", "regulon"]).any()
for _, group in fits.groupby(["design", "method"]):
    assert set(group.regulon) == set(old.index)

def verify(filename, frame, keys):
    result = pd.read_table(out / filename).set_index(keys)
    expected = frame.set_index(keys)
    assert result.index.is_unique and expected.index.is_unique and set(result) == set(expected)
    pd.testing.assert_frame_equal(result[expected.columns].sort_index(), expected.sort_index(),
                                  check_dtype=False, check_exact=False, rtol=1e-10,
                                  atol=2e-9 if filename == "warnings.tsv" else 1e-12, obj=filename)

# 先从奇异标记和原始收敛代码重建分类，核对默认模型与第 38 步的对应。
def classify(table):
    return np.select([table.residual.isna(), table.code_ok == False, table.singular == True],
                     ["CONSTANT", "WARNING", "BOUNDARY"], default="REGULAR")

assert (fits.status == classify(fits)).all()
meta = ["design", "method", "n_mc", "type_term", "unit_term", "units"]
counts = fits.groupby(meta + ["status"]).size().unstack(fill_value=0)
counts.columns = counts.columns.str.lower()
counts.columns.name = None
verify("counts.tsv", counts.reset_index(), ["design", "method"])
i = fits.set_index(["design", "method", "regulon"]).sort_index()
main = i.loc[("samples", "bobyqa")]
base = i.loc[("labels", "default")]
assert (base.status == classify(old.rename(columns={"converged": "code_ok"}).loc[base.index])).all()
assert len(bd) == 71 and set(bd.index) == set(main.index[main.singular == True])
assert (bd.max_fraction_change < 1e-4).all() and (bd.delta_reml.abs() < 1e-5).all()
result = main[["status", "boundary", "organ", "cell_type", "unit", "residual"]].rename(columns={"unit": "sample"})
result["old_status"], result["old_boundary"] = base.status, base.boundary
result["labels_refit"] = i.loc[("labels", "bobyqa")].status
result["samples_default"] = i.loc[("samples", "default")].status
result = result.join(pair[["positive_mc", "positive_pairs", "spearman", "centered_spearman", "known_ge3_spearman"]])
verify("variance.tsv", result.reset_index(), ["regulon"])

issues = []
for r in fits[fits.max_grad > 0.002].itertuples():
    assert r.method == "default" and r.status == "WARNING"
    same, final = i.loc[(r.design, "bobyqa", r.regulon)], main.loc[r.regulon]
    issues.append(dict(regulon=r.regulon, design=r.design, max_grad=r.max_grad, default_unit=r.unit,
                       refit_unit=same.unit, refit_status=same.status, refit_boundary=same.boundary,
                       default_minus_refit_reml=r.reml-same.reml, final_status=final.status,
                       final_sample=final.unit, diagnostic=r.diagnostic))
assert len(issues) == (fits.status == "WARNING").sum() == 10
verify("warnings.tsv", pd.DataFrame(issues), ["design", "regulon"])

def sample_zero(f):
    return f.boundary.str.split("+", regex=False).apply(lambda terms: "sample" in terms).where(f.residual.notna())

s = pd.DataFrame({"sample": main.unit, "sample_zero": sample_zero(main)})
for design in ["nested", "no_flag"]:
    alt = i.loc[(design, "bobyqa")]
    s[design+"_sample"], s[design+"_zero"] = alt.unit, sample_zero(alt)
    s[design+"_boundary"], s[design+"_change"] = alt.boundary, alt.unit - main.unit
verify("sensitivity.tsv", s.reset_index(), ["regulon"])
print("PASS 58D independent", len(result), "regulons,", len(issues), "warnings,", len(counts), "model settings")
