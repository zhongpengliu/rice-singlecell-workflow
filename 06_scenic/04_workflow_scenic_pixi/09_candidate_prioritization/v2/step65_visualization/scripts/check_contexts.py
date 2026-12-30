"""复检 65D。按 62A 的两份样本重算相关与背景差，按 63A 和 62B 的标签重建矩阵。"""
from verify65 import RUN, P, ROOT, R, rows, Figure, args

dest = ROOT/"contexts"/args()
g = Figure(dest,"G_types",8)
h = Figure(dest,"H_samples",9)
tab = rows(R/"review.tsv")
wanted = {r["target"]:r for r in tab}
def key(x):
    return x["TF"],x["target"],x["organ"],x["cell_type"]

def get(path):
    part = [x for x in rows(path) if x["target"] in wanted and x["cell_type"]!="ALL"]
    out = {key(x):x for x in part}
    assert len(part)==len(out)==784
    return out

raw = get(P/"step62_expression_support/cell_type"/RUN/"robust.tsv")
old = get(P/"step62_expression_support/review"/RUN/"robust_contexts.tsv")
ev = get(P/"step63_robustness/sensitivity"/RUN/"robust_contexts.tsv")
assert set(raw)==set(old)==set(ev)
codes = [("Culm","Vascular_cylinder","维管柱"),("Culm","Procambium","原形成层"),
         ("Culm","Cortex","皮层"),("Culm","Collenchymatous_cell","厚角细胞"),
         ("Root","Exodermis","外皮层"),("Root","Root_cap","根冠"),
         ("Root","Vascular_cylinder","维管柱"),("Root","Endodermis","内皮层"),
         ("SP","Stigmata","柱头"),("SP","Filament","花丝"),("SP","Epidermis","表皮"),
         ("SAM","Guard_cell","保卫细胞")]
orgs = {"Root":"冠根","Culm":"茎秆","SP":"幼穗","SAM":"茎尖"}
for k,value in orgs.items():
    g.text("org-"+k,value)
assert {k[2:] for k in ev if ev[k]["strict"]=="1" or ev[k]["strong_opposite"]=="1"}=={x[:2] for x in codes}
ids = [z.get("data-target") for z in g.root.findall("{*}g")]
assert len(ids)==len(set(ids))==14 and set(ids)==set(wanted)
assert [wanted[v]["first_review"] for v in ids]==["1"]*11+["0"]*3
g.count("tile-",168)
expected = []
for i,target in enumerate(ids):
    tf = wanted[target]["TF"]
    g.text(f"gene-{i}",target)
    sub = [v for k,v in old.items() if k[:2]==(tf,target)]
    g.text(f"can-{i}",sum(z["localized"]!="NA" for z in sub))
    g.text(f"strict-{i}",sum(z["sensitivity"]=="1" for z in sub))
    for j,(organ,cell,label) in enumerate(codes):
        g.text(f"type-{j}",label)
        k = tf,target,organ,cell
        a,b,c = raw[k],old[k],ev[k]
        color = "#e1e6e7" if b["localized"]=="NA" else "#eff4f4"
        if c["strong_opposite"]=="1":
            color = "#fff0e6"
        if b["localized"]=="1":
            color = "#e1f3ec"
        if b["sensitivity"]=="1":
            color = "#d8e7fb"
            mc = min(int(a[f"Rep{n}_{field}"]) for n in (1,2) for field in ("n_mc","other_mc"))
            if mc>=20 and float(b["min_corr"])>=.4 and min(float(b["min_delta_pp"]),float(b["min_equal_pp"]))>=15:
                color = "#007567"
            elif b["rss_type"]==b["rss_organ"]=="KEPT":
                color = "#3859a0"
            if color in ("#007567","#3859a0"):
                expected.append((a,orgs[organ]+" · "+label))
        g.attr(f"tile-{i}-{j}","fill",color)
        g.attr(f"tile-{i}-{j}","x",312+85*j)
        g.attr(f"tile-{i}-{j}","y",363+38*i+10*(i>=11))

assert len(expected)==15 and len(set(v[0]["target"] for v in expected))==14
h.count("gene-",15)
h.count("gap-",15)
for i,(r,group) in enumerate(expected):
    h.text(f"gene-{i}",r["target"])
    h.text(f"type-{i}",group)
    for short,col in [("mc","n_mc"),("joint","joint_n")]:
        h.text(f"min_{short}-{i}",min(int(r["Rep1_"+col]),int(r["Rep2_"+col])))
    for j,n in enumerate(("Rep1","Rep2")):
        lo = min(float(r[n+"_pearson"]),float(r[n+"_spearman"]))
        h.text(f"v-{i}-{j}",f"{lo:.3f}")
        h.attr(f"r{j+1}-{i}","x" if j else "cx",469+720*lo-5*j)
    pp = min(float(r[rep+"_"+k]) for rep in ("Rep1","Rep2") for k in ("delta_joint_pp","equal_joint_pp"))
    h.text(f"pp-{i}",f"{pp:.2f}")
    h.attr(f"gap-{i}","width",pp*6)
print("PASS 65D 14 x 56 groups, 168 tiles, 15 context rows, 30 plotted correlations")
