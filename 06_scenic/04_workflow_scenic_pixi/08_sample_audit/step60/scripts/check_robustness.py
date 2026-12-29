"""复检 E、F、G。从分类计数、配对 AUC、原 RSS 和各对照全榜复算。"""
import numpy as np
import pandas as pd
from inspect_figures import BASE, ROOT, Figure, names

folder = ROOT/"robustness"/names()[0]
e = Figure(folder,"E_composition",6)
f = Figure(folder,"F_settings",7)
g = Figure(folder,"G_ranks",8)
def read(key):
    return pd.read_table(BASE/key,float_precision="round_trip")

# 采用第 58 步两份样本的原始计数重算 TV，同时重建 AUC 的两种加权差异。
pairs = read("step58/pairs/rice/pairs.tsv")
means = read("step58/pairs/rice/paired_auc.tsv")
assert len(pairs)==56 and len(means)==7840
for k,t in pairs.groupby("organ"):
    block = t.set_index("cell_type")
    for field,key in [("n_cells","cell"),("n_metacells","mc")]:
        u,v = [block[field+"_Rep"+s] for s in "12"]
        tv = 1-np.minimum(u/u.sum(),v/v.sum()).sum()
        e.text(k+"-"+key,f"{tv:.4f}")
        e.coord(k+"-"+key+"-bar","width",305*tv/.35)
        if k=="Root" and key=="cell":
            assert u.Epidermis==6625 and v.Epidermis==1864
    raw,balanced = [],[]
    for j in "12":
        m = means[means.organ==k].pivot(index="cell_type",columns="regulon",values="auc"+j)
        assert m.shape==(len(block),140)
        w = block.loc[m.index,"n_metacells_Rep"+j]
        raw.append(m.T@w/w.sum())
        balanced.append(m.mean())
    # 140 个 Regulon 中有一列全零活性，绝对差之和除以 139 个非恒定列。
    gap = abs(raw[1]-raw[0]).sum()/139
    eq = abs(balanced[1]-balanced[0]).sum()/139
    e.text(k+"-raw",f"{gap:.6f}")
    e.text(k+"-equal",f"{eq:.6f}")
    e.text(k+"-change",f"{(eq-gap)/gap:+.1%}")

# 原始第 35 步器官均值和第 39 步全榜作为基准。
keys = ["grouping","group","regulon"]
old = pd.read_table("06_downstream/rss/rice/rss_ranks.tsv")
top = old[old["rank"]<=10].set_index(keys)["rank"]
assert top.index.is_unique and len(top)==390
split = read("step59/rss/rice/scores.tsv")
tests = read("step59/sensitivity/rice/scores.tsv")
scores = pd.concat([split,tests],ignore_index=True)
ranks = scores.pivot(index=keys,columns="scenario",values="rank").reindex(top.index)
assert (ranks.full==top).all()
means0 = pd.read_table("06_downstream/organ_activity/rice/organ_mean.tsv",index_col="id")
sd = means0.std(axis=1)
alt = read("step59/sensitivity/rice/organ_mean.tsv")
main = ["Rep1","Rep2","sample_equal","type_equal","no_flag","known","min3","combined"]
for k in main[2:]+["six_organs"]:
    vector = alt[alt.scenario==k].pivot(index="regulon",columns="organ",values="mean_auc").std(axis=1)
    for t in [6,30]:
        count = len(sd.nlargest(t).index.intersection(vector.nlargest(t).index))
        f.text(k+"-top"+str(t),f"{count} / {t}")
    total = tests[tests.scenario==k].groupby(["grouping","group"]).ngroups*10
    kept = (ranks[k]<=10).sum()
    f.text(k+"-kept",f"{kept} / {total}")
    f.text(k+"-pct",f"{kept/total:.1%}")
    f.coord(k+"-bar","width",kept*290/total)
available = ranks[main].notna().all(axis=1)
assert available.sum()==360
assert (ranks.loc[available,["sample_equal","type_equal"]]>10).sum().tolist()==[1,51]

# 对照全榜决定每一格的形状、颜色和位置，并抽取对应 PDF 色块中心。
both = (ranks[["Rep1","Rep2"]]<=10).all(axis=1)
keep = (ranks[main]<=10).all(axis=1)&available
assert both.sum()==337 and keep.sum()==277
assert len([name for name in g.items if name.startswith("rg-")])==390
for (level,k),sub in top.groupby(level=[0,1]):
    g.text("name-"+k,k)
    g.text("both-"+k,int(both.loc[sub.index].sum()))
    n = available.loc[sub.index].sum()
    assert n in [0,10]
    g.text("all-"+k,int(keep.loc[sub.index].sum()) if n else "NA")
    label = g.items["name-"+k]
    for idx,rank in sub.items():
        key = f"rg-{k}-{int(rank)}"
        marker = g.items[key]
        x = float(label.get("x"))+280+23*(rank-1)
        y = float(label.get("y"))-7
        if not available.loc[idx]:
            color,shape,h = "#465f69","rect",5
        elif keep.loc[idx]:
            color,shape,h = "#067568","rect",14
        else:
            color,shape,h = "#b64a28","circle",14
        assert marker.tag.endswith("}"+shape) and marker.get("fill")==color,key
        if shape=="circle":
            g.coord(key,"cx",x)
            g.coord(key,"cy",y)
            g.coord(key,"r",7)
        else:
            g.coord(key,"x",x-7)
            g.coord(key,"y",y-(7 if h==14 else 2))
            g.coord(key,"width",14)
            g.coord(key,"height",h)
        px,py = int(x/2),int(y/2)
        chip = g.render[py-1:py+2,px-1:px+2].astype(float)
        ref = [int(color[j:j+2],16) for j in (1,3,5)]
        assert abs(chip-ref).max(axis=2).min()<28,key
print("PASS 60C independent 8 TV and AUC comparisons, 7 scenarios, 390 positions on SVG and PDF")
