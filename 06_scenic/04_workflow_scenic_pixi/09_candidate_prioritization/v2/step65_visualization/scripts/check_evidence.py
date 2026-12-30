"""复检 65B。分别从逐关系和逐组表重建 TF 分段与组别分母。"""
from collections import defaultdict, Counter
from verify65 import Figure, R, E, ROOT, rows, args

dest = ROOT/"evidence"/args()
c = Figure(dest,"C_factors",4)
d = Figure(dest,"D_paths",5)
edges = rows(R/"robust.tsv")
tf = defaultdict(list)
for r in edges:
    tf[r["TF"]].append(r)
assert len(tf)==7 and len(edges)==187
for i,gene in enumerate(sorted(tf,key=lambda g:(-len(tf[g]),g))):
    sub = tf[gene]
    c.text(f"tf-{i}",gene)
    c.text(f"n-{i}",len(sub))
    models = {r["model_status"] for r in sub}
    tests = {r["tf_pos_p1_pass"] for r in sub}
    assert len(models)==len(tests)==1
    c.text(f"model-{i}",("常规" if "REGULAR" in models else "边界")+"拟合   ·   位置检验"+("通过" if "1" in tests else "未通过"))
    cursor = 364
    for code in ("G1","G2","G3","G4","GU"):
        n = sum(r["final_grade"]==code for r in sub)
        c.text(f"n-{i}-{code}",n)
        k = f"seg-{i}-{code}"
        assert (k in c.items)==(n>0)
        if n:
            c.attr(k,"x",cursor)
            c.attr(k,"width",n*6)
            cursor += n*6
    c.text(f"matched_focus-{i}",sum(x["expr_match_status"]=="MATCHED" for x in sub))
    c.text(f"strong_opposite-{i}",sum(int(x["strong_opposite_groups"])>0 for x in sub))
    c.text(f"first_review-{i}",sum(int(x["first_review"]) for x in sub))

context = rows(E/"robust_contexts.tsv")
assert len(context)==10472
by_type = defaultdict(Counter)
via = [set(),set()]
for r in context:
    group = (r["organ"],r["cell_type"])
    tally = by_type[group]
    tally["can"] += r["base"]!="NA"
    if r["strict"]!="1":
        continue
    tally["all"] += 1
    for i,yes in enumerate([r["settings_hit"]=="27",r["rss_type"]==r["rss_organ"]=="KEPT"]):
        if yes:
            via[i].add((r["TF"],r["target"]))
            tally[i] += 1
assert not via[0]&via[1] and [len(s) for s in via]==[8,6]
for j,part in enumerate(via):
    d.text(f"path-{j}",len(part))
    d.text(f"first-{j}",sum((r["TF"],r["target"]) in part and r["expr_match_status"]=="MATCHED" and
                             int(r["strong_opposite_groups"])==0 for r in edges))
types = sorted(g for g,x in by_type.items() if x["all"])
assert len(types)==10 and sum(by_type[g]["all"] for g in types)==52
assert sum(int(r["strict_groups"])>0 for r in edges)==41
for i,g in enumerate(types):
    v = by_type[g]
    d.text(f"type-{i}",g[1])
    d.text(f"organ-{i}",{"Root":"冠根","Culm":"茎秆","SP":"幼穗"}[g[0]])
    d.text(f"total-{i}",v["can"])
    d.attr(f"strict-{i}","width",v["all"]*22)
    if v[0]+v[1]:
        assert not v[0]*v[1]
        d.attr(f"subset-{i}","width",(v[0]+v[1])*22)
        d.attr(f"subset-{i}","fill","#007567" if v[0] else "#3859a0")
    for j,n in enumerate([v["all"],v[0],v[1]]):
        d.text(f"cell-{i}-{j}",n)
print("PASS 65B",len(tf),"TFs",len(types),"types",sum(map(len,via)),"review edges")
