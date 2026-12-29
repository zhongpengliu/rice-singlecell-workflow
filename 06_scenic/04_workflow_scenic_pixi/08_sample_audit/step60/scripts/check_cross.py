"""复检 H。使用原第 39 步排名及全部主对照名次，按不同 Regulon 重新计数。"""
from collections import Counter
import csv
import pandas as pd
from inspect_figures import ROOT, BASE, Figure, names, rows

folder = ROOT/"cross"/names()[0]
h = Figure(folder,"H_regulons",9)
models = {r["regulon"]:r["status"] for r in rows("step58/fits/samples/rice/fits.tsv") if r["method"]=="bobyqa"}
ref = pd.read_table("06_downstream/rss/rice/rss_ranks.tsv")
original = ref[ref["rank"]<=10].set_index(["grouping","group","regulon"])
assert len(models)==140 and len(original)==390 and original.index.is_unique
scenarios = {"Rep1","Rep2","sample_equal","type_equal","known","no_flag","min3","combined"}
seen = {k:[] for k in original.index}
for part in ["rss","sensitivity"]:
    with (BASE/f"step59/{part}/rice/scores.tsv").open() as f:
        for x in csv.DictReader(f,delimiter="\t"):
            key = x["grouping"],x["group"],x["regulon"]
            if key in seen and x["scenario"] in scenarios and x["rank"]!="NA":
                seen[key].append((x["scenario"],int(x["rank"])))

summary = {k:Counter() for k in models}
for (_,_,k),values in seen.items():
    assert len(values)==len({s for s,r in values})
    field = "n_unavailable" if len(values)<8 else ("n_retained" if max(r for s,r in values)<=10 else "n_dropped")
    summary[k][field] += 1
    summary[k]["n_top10"] += 1
counts = Counter()
source = pd.read_table(folder/"regulons.tsv",dtype=str,keep_default_na=False).set_index("regulon",verify_integrity=True)
assert set(source.index)==set(models)
for name,c in summary.items():
    r = source.loc[name]
    assert r.status==models[name]
    e = c["n_retained"]+c["n_dropped"]
    assert (int(r.n_top10),int(r.n_unavailable),int(r.n_evaluable))==(c["n_top10"],c["n_unavailable"],e)
    for field in ["n_retained","n_dropped"]:
        assert r[field]==(str(c[field]) if e else "NA")
    pattern = {(True,True):"mixed",(True,False):"all_comparable",(False,True):"none_retained",
               (False,False):"unavailable" if c["n_top10"] else "not_listed"}
    expected = pattern[c["n_retained"]>0,c["n_dropped"]>0]
    assert r.pattern==expected
    counts[expected] += 1
for key,n in counts.items():
    if key!="not_listed":
        h.text("n-"+key,n)
        h.coord("bar-"+key,"width",271*n/60)
for status in ["REGULAR","BOUNDARY","ALL"]:
    for field in ["n_retained","n_dropped","n_unavailable","n_top10"]:
        h.text(status+"-"+field,sum(c[field] for k,c in summary.items() if status=="ALL" or models[k]==status))
assert counts["not_listed"]==22 and counts["mixed"]==54 and counts["all_comparable"]==51
one = sum(c["n_retained"]==1 and c["n_dropped"]==0 for c in summary.values())
assert one==23
h.text("coverage",f"51 个中，{one} 个仅一组可比，{51-one} 个有多组可比。")
print("PASS 60D independent 140 rows, 390 ranks, 5 outcomes and model cross-tabulation")
