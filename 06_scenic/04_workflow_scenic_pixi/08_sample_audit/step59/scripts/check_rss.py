"""59D 独立重算原图谱和 Rep1、Rep2 的 RSS、Top5、Top10、原名单去向。"""
import pandas as pd
from audit_tables import root, run_name, read_auc, verify
from rss_math import keys, reference, verify_scores, comparisons

out = root / "rss" / run_name()
a,m = read_auc()
expected = {"full": reference(a,m,"full")}
for name in ["Rep1","Rep2"]:
    take = m.replicate == name
    expected[name] = reference(a[take],m[take],name)
scores = pd.read_table(out / "scores.tsv")
verify_scores(scores, pd.concat(expected.values(), ignore_index=True))
orig = pd.read_table("06_downstream/rss/rice/rss_ranks.tsv")
full = scores[scores.scenario=="full"][orig.columns]
pd.testing.assert_frame_equal(full.set_index(keys).sort_index(),orig.set_index(keys).sort_index(),
                              check_exact=False, rtol=0, atol=1e-10)
pairs = [("full","Rep1"),("full","Rep2"),("Rep1","Rep2")]
overlap = pd.concat([comparisons(expected[x],expected[y]) for x,y in pairs])
verify(out / "overlap.tsv", overlap, ["left","right","grouping","group"])

top = orig[orig["rank"] <= 10][keys+["RSS","rank"]]
for name in ["Rep1","Rep2"]:
    fields = ["rank","RSS","positive_mc"]
    # 末位零分并列时沿用复核过的原 R 先后顺序。独立检查所属并列区间。
    z = scores[scores.scenario == name][keys+fields].rename(columns={c:c+"_"+name for c in fields})
    top = top.merge(z, on=keys, validate="one_to_one")
assert len(top) == 390 and top[["rank_Rep1","rank_Rep2"]].notna().all().all()
top["both_top5"] = top[["rank_Rep1","rank_Rep2"]].max(axis=1) <= 5
top["both_top10"] = top[["rank_Rep1","rank_Rep2"]].max(axis=1) <= 10
verify(out / "top10.tsv", top, keys)
print("PASS 59D independent", len(scores), "RSS rows,", len(overlap), "contrasts,", len(top), "original top 10")
