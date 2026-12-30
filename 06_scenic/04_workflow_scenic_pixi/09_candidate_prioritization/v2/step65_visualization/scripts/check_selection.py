"""复核 65A。用第 50 步重建筛选分母，按第 63 步的原始条件重算 187 个标记。"""
from verify65 import RUN, Figure, P, ROOT, R, args, rows

dest = ROOT/"selection"/args()
a = Figure(dest,"A_selection",2)
b = Figure(dest,"B_grades",3)
up = rows(P.parent.parent/"07_validation/integration/rice/all_edges.tsv")
assert len(up)==len({(r["TF"],r["target"]) for r in up})==19424
series = [len(up), sum(r["source"]!="NA" for r in up),
          sum(int(r["overlap_profiles"])>0 for r in up if r["overlap_profiles"]!="NA"),
          sum(r["dap_status"]=="SUMMIT_MULTI" for r in up), sum(r["grade"]!="NA" for r in up),
          sum(r["grade"] in ("P1","P2") for r in up),sum(r["grade"]=="P1" for r in up),
          sum(r["primary_hit"]=="1" for r in up),sum(r["stability_flag"]=="ALL_96" for r in up)]
assert series==[19424,1999,1150,740,628,521,364,333,187], series
for i,n in enumerate(series):
    a.text(f"count-{i}",f"{n:,}")
    if i:
        old = series[i-1]
        a.text(f"lost-{i}",f"{old-n:,}")
        a.text(f"rate-{i}",f"{n/old:.1%}")
        a.attr(f"bar-{i}","width",300*n/old)
a.count("bar-",8)

data = rows(P/"step63_robustness/comparison"/RUN/"robust.tsv")
by_grade = {k:[] for k in ["G1","G2","G3","G4","GU"]}
priority = {(r["TF"],r["target"]) for r in rows(R/"review.tsv") if r["first_review"]=="1"}
for r in data:
    tag = ("GU" if int(r["eligible_10"])==0 else "G1" if r["all_27"]=="1" else
           "G2" if int(r["strict_groups"]) else "G3" if int(r["base_groups"]) else "G4")
    by_grade[tag].append(r)
    key = "edge-"+r["review_order"]
    if tag!="GU":
        b.attr(key,"fill","#007567" if r["match_status"]=="MATCHED" else "#ffffff")
    assert ("strong-"+r["review_order"] in b.items)==(int(r["strong_opposite_groups"])>0)
b.count("edge-",187)
b.count("strong-",23)
for tag,y in zip(by_grade,[366,454,603,754,850]):
    subset = by_grade[tag]
    status = [x["match_status"] for x in subset]
    for j,n in enumerate([len(subset),status.count("MATCHED"),status.count("NO_REFERENCE"),
                          sum(int(x["strong_opposite_groups"])>0 for x in subset),
                          sum((x["TF"],x["target"]) in priority for x in subset)]):
        b.text(f"{tag}-{j}",n)
    order = sorted(subset,key=lambda x:(x["match_status"],int(x["strong_opposite_groups"])>0,int(x["review_order"])))
    for j,r in enumerate(order):
        key = "edge-"+r["review_order"]
        b.attr(key,"cy" if tag!="GU" else "y1",y+22*(j//28)-11*((len(order)-1)//28))
print("PASS 65A",series,"187 edges")
