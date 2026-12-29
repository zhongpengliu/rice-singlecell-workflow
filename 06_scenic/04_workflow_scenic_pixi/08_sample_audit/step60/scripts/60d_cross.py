"""60D  用 Regulon ID 交叉核对模型和排名。查看 cross/运行名/H 和 regulons.tsv。"""
import pandas as pd
from panel import Page, table, output, INK, MUTED, TEAL, BLUE, RED, GRAY, LIGHT, PALE

out = output("cross")
v = table("step58/review/rice/variance.tsv").set_index("regulon",verify_integrity=True)
top = table("step59/review/rice/top10.tsv")
assert len(v)==140 and len(top)==390 and set(top.regulon)<=set(v.index)
assert not top.duplicated(["grouping","group","regulon"]).any()
assert (top.n_available.eq(8)==top.kept10.notna()).all()

# 同一个 Regulon 可有多次入榜。保留不能比较和从未入榜的行。
rows = []
for name, model in v.iterrows():
    ranks = top.loc[top.regulon==name,"kept10"]
    n = len(ranks)
    e = int(ranks.count())
    k = int(ranks.sum())
    if n==0:
        group = "not_listed"
    elif e==0:
        group = "unavailable"
    elif k==e:
        group = "all_comparable"
    elif k>0:
        group = "mixed"
    else:
        group = "none_retained"
    rows.append([name,model.status,n,e,n-e,k if e else None,e-k if e else None,group])
cols = ["regulon","status","n_top10","n_evaluable","n_unavailable","n_retained","n_dropped","pattern"]
data = pd.DataFrame(rows,columns=cols)
for c in ["n_retained","n_dropped"]:
    data[c] = data[c].astype("Int64")
counts = data.pattern.value_counts()
assert counts.to_dict()=={"all_comparable":51,"mixed":54,"none_retained":10,"unavailable":3,"not_listed":22}
assert data.n_retained.sum()==277 and data.n_dropped.sum()==83 and data.n_unavailable.sum()==30

p = Page(9, "图 H     /     第 58、59 步", "105 个 Regulon 至少在一个分组中始终入榜",
         "390 个分组条目对应 118 个不同的 Regulon。同一 ID 在不同分组中可能表现不同。以下统计只考察原前 10 中的条目。")
p.text(62,247,"按 Regulon 去重",26,INK,True)
p.text(62,293,"每个 ID 只归入一种情况",20,MUTED)
labels = [("all_comparable","所有可比分组都保留",TEAL),("mixed","部分保留，部分跌出",BLUE),
          ("none_retained","所有可比分组均跌出",RED),("unavailable","没有可比分组",MUTED)]
for j,(key,label,color) in enumerate(labels):
    y = 363+75*j
    n = counts[key]
    p.text(62,y,label,21,INK)
    p.box(313,y-20,271,22,LIGHT)
    p.box(313,y-20,271*n/60,22,color,"bar-"+key)
    p.text(654,y,n,27,color,True,"end","n-"+key,True)
p.box(62,654,605,122,PALE)
p.text(86,703,"51 + 54 = 105",34,TEAL,True,latin=True)
all_kept = data.loc[data.pattern=="all_comparable","n_evaluable"]
one = int((all_kept==1).sum())
p.text(86,748,f"51 个中，{one} 个仅一组可比，{len(all_kept)-one} 个有多组可比。",21,INK,key="coverage")

p.line(714,223,714,783)
p.text(761,247,"按分组条目查看主模型状态",26,INK,True)
p.text(761,293,"同一个 ID 在不同分组分别计数",20,MUTED)
for x,s in [(761,"模型"),(1004,"始终保留"),(1127,"曾跌出"),(1268,"不可比"),(1378,"合计")]:
    p.text(x,367,s,19,MUTED,anchor="start" if x==761 else "end")
for i,(k,label) in enumerate([("REGULAR","常规"),("BOUNDARY","边界"),("ALL","合计")]):
    z = data if k=="ALL" else data[data.status==k]
    y = 433+i*69
    p.line(761,y-41,1378,y-41)
    p.text(761,y,label,21,INK,True)
    for x,c,color in [(1004,"n_retained",TEAL),(1127,"n_dropped",RED),(1268,"n_unavailable",MUTED),(1378,"n_top10",INK)]:
        p.text(x,y,z[c].sum(),24,color,True,"end",k+"-"+c,True)
p.text(761,665,"边界拟合也有 119 个条目始终入榜。",22,INK,True)
p.text(761,715,"方差分量是否接近零与排名能否保持，",21,MUTED)
p.text(761,751,"回答的是两个不同的问题。",21,MUTED)
p.note("140 个 Regulon 全部保留在交叉表中。118 个进入过原前 10，另 22 个未入榜，后者含 1 个全零列。",
       "建议同时列出候选所在的分组、原始名次、对照名次和模型状态。排名稳健性不能替代独立样本或直接调控证据。")

out.mkdir(parents=True)
data.to_csv(out/"regulons.tsv",sep="\t",index=False,na_rep="NA",mode="x")
p.save(out,"H_regulons")
print("PASS 60D",out,"140 IDs, 118 listed, 105 retained in at least one group. 请结合分组解释。")
