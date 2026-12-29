"""复检 C、D。由 7,840 行配对均值重算排序相关，从逐个拟合结果还原交叉表。"""
from collections import Counter
import pandas as pd
from inspect_figures import BASE, ROOT, names, rows, Figure

folder = ROOT/"replicates"/names()[0]
p = Figure(folder,"C_pairs",4)
d = Figure(folder,"D_variance",5)
data = pd.read_table(BASE/"step58/pairs/rice/paired_auc.tsv",float_precision="round_trip")
assert len(data)==7840
index = ["organ","cell_type"]
a,b = [data.pivot(index=index,columns="regulon",values=k) for k in ["auc1","auc2"]]
assert a.shape==b.shape==(56,140)
use = (a!=0).any() | (b!=0).any()
assert use.sum()==139
a,b = a.loc[:,use],b.loc[:,use]

def rho(x,y,axis):
    left = x.round(10).rank(axis=axis)
    right = y.round(10).rank(axis=axis)
    return left.corrwith(right,axis=axis)

both_zero = (a==0)&(b==0)
center = lambda x: x-x.groupby(level="organ").transform("mean")
profile = rho(a,b,1)
reg = rho(a,b,0)
assert reg.idxmin()=="LOC_Os01g17000(+)"
for i,v in enumerate([profile,rho(a.mask(both_zero),b.mask(both_zero),1),reg,rho(center(a),center(b),0)]):
    assert v.notna().all()
    p.text(f"mid-{i}",f"{v.median():.4f}")
    p.text(f"min-{i}",f"{v.min():.4f}")
for k,z in profile.groupby(level="organ"):
    p.text(k+"-n",len(z))
    p.text(k+"-min",f"{z.min():.4f}")
    p.coord(k+"-median","cx",272+404*(z.median()-.92)/.08)

# 独立按第 38 步奇异、收敛和恒定标记分类。主模型取 16 样本的 bobyqa 行。
old = pd.read_table("06_downstream/variance/rice/variance.tsv",index_col="regulon",dtype=str)
assert old.index.is_unique and len(old)==140
def classify(r):
    if r.status=="ZERO_VARIANCE":
        return "CONSTANT"
    if r.converged=="FALSE":
        return "WARNING"
    return "BOUNDARY" if r.singular=="TRUE" else "REGULAR"

fits = {}
for k in ["labels","samples","nested","no_flag"]:
    for x in rows(f"step58/fits/{k}/rice/fits.tsv"):
        group = fits.setdefault((k,x["method"]),{})
        assert x["regulon"] not in group
        group[x["regulon"]] = x
for i,key in enumerate([("labels","default"),("labels","bobyqa"),("samples","default"),
                        ("samples","bobyqa"),("nested","bobyqa"),("no_flag","bobyqa")]):
    assert set(fits[key])==set(old.index)
    counts = Counter(x["status"] for x in fits[key].values())
    assert counts["CONSTANT"]==1
    for t in ["regular","boundary","warning"]:
        d.text(f"fit-{i}-{t}",counts[t.upper()])
main = fits[("samples","bobyqa")]
dest = Counter()
for k,r in old.iterrows():
    original = classify(r)
    assert original==fits[("labels","default")][k]["status"]
    dest[original,main[k]["status"]] += 1
for t in ["REGULAR","BOUNDARY","WARNING"]:
    u,v = dest[t,"REGULAR"],dest[t,"BOUNDARY"]
    d.text(t+"-n",u+v)
    for key,n in [("good",u),("edge",v)]:
        d.text(t+"-"+key,n)
        d.coord(t+"-"+key+"bar","width",200*n/(u+v))
def near_zero(x):
    return float(x["unit"])<1e-8*float(x["residual"])
for k in ["nested","no_flag"]:
    other = fits[(k,"bobyqa")]
    changed = sum(near_zero(main[t])!=near_zero(other[t]) for t in a.columns)
    d.text(k+"_zero",f"{changed} / 139")
assert sum(near_zero(main[t]) for t in a.columns)==71
print("PASS 60B independent 7840 means, 56 pairs, 140 old outcomes, 6 model settings")
