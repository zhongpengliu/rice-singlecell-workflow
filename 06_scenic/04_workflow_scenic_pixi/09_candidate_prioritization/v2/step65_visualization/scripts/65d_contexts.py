"""65D。14 个靶基因的类型矩阵和 15 条路径记录的样本实测指标。"""
from graphics65 import Page, G, E, read, review, output, require, TEAL, BLUE, RUST, INK, SUB, RULE, MINT, ICE, WARM, PALE, MONO, EN

out = output("contexts")
edges = review()
data = read(E/"robust_contexts.tsv")
pairs = {(x["TF"],x["target"]) for x in edges}
by_pair = {key:{} for key in pairs}
for x in data:
    pair = x["TF"],x["target"]
    if pair in pairs:
        k = x["organ"],x["cell_type"]
        require(k not in by_pair[pair],"重复组别")
        by_pair[pair][k] = x
require(len(pairs)==14 and all(len(s)==56 for s in by_pair.values()),"14 × 56 个分组")
# 纸面显示有加严命中或强反向的类型。末两列始终按 56 组统计。
types = [("Culm","Vascular_cylinder","维管柱"),("Culm","Procambium","原形成层"),
         ("Culm","Cortex","皮层"),("Culm","Collenchymatous_cell","厚角细胞"),
         ("Root","Exodermis","外皮层"),("Root","Root_cap","根冠"),
         ("Root","Vascular_cylinder","维管柱"),("Root","Endodermis","内皮层"),
         ("SP","Stigmata","柱头"),("SP","Filament","花丝"),("SP","Epidermis","表皮"),
         ("SAM","Guard_cell","保卫细胞")]
zh = {"Culm":"茎秆","Root":"冠根","SP":"幼穗","SAM":"茎尖"}
active = {k for part in by_pair.values() for k,v in part.items() if v["strict"]=="1" or v["strong_opposite"]=="1"}
require(active=={x[:2] for x in types},"加严和强反向的类型清单")
out.mkdir(parents=True)


def state(r):
    if r["base"]=="NA":
        return "na"
    if r["strong_opposite"]=="1":
        return "opp"
    if r["settings_hit"]=="27":
        return "full"
    if r["strict"]=="1":
        return "rss" if r["rss_type"]==r["rss_organ"]=="KEPT" else "strict"
    return "base" if r["base"]=="1" else "none"


p = Page(8,"G     /     细胞类型分布","14 条关系在不同细胞类型中的表现",
         "图中列出出现加严命中或强反向的 12 个组合。每行对应一条 TF 与靶基因关系，顺序与图 E 一致。")


def tile(cx, y, code, width, key=""):
    color = {"full":TEAL,"rss":BLUE,"strict":"#d8e7fb","base":MINT,
             "none":"#eff4f4","na":"#e1e6e7","opp":WARM}[code]
    p.box(cx-width/2,y-15,width,30,color,key,3)
    if code in ["full","rss"]:
        p.txt(cx,y+6,"27" if code=="full" else "R",17,"white",True,"middle",font=EN)
    elif code=="strict":
        p.path(f"M{cx} {y-8} l8 8 l-8 8 l-8 -8 Z",BLUE,1,fill=BLUE)
    elif code=="base":
        p.dot(cx,y,5,TEAL)
    elif code=="opp":
        p.path(f"M{cx-7} {y-7} l14 14 M{cx-7} {y+7} l14 -14",RUST,3.2)
    elif code=="na":
        p.line(cx-6,y+7,cx+6,y-7,"#82959a",2)


for x,s,t in [(93,"full","27 项全中"),(296,"rss","加严且双榜"),(526,"strict","其他加严"),
              (737,"base","仅基础"),(910,"opp","强反向"),(1093,"none","可比未命中"),(1333,"na","不可比")]:
    tile(x,251,s,40)
    p.txt(x+31,258,t,20,INK)
p.txt(80,333,"靶基因",20,SUB,True)
xs = [351+j*85 for j in range(12)]
for org in zh:
    xx = [xs[j] for j,q in enumerate(types) if q[0]==org]
    p.txt(sum(xx)/len(xx),307,zh[org],19,TEAL,True,"middle",f"org-{org}")
    p.line(min(xx)-37,317,max(xx)+37,317,TEAL,2)
for j,(_,_,label) in enumerate(types):
    p.txt(xs[j],346,label,18,INK,False,"middle",f"type-{j}")
p.txt(1457,307,"全部 56 组",19,SUB,True,"middle")
p.line(1383,317,1527,317,SUB,2)
for x,label in [(1419,"可比"),(1494,"加严")]:
    p.txt(x,346,label,18,INK,True,"middle")
paths = []
for i,r in enumerate(edges):
    part = by_pair[r["TF"],r["target"]]
    y = 378+38*i+10*(i>=11)
    p.gene(r)
    p.txt(78,y+7,r["target"],21,INK if r["first_review"]=="1" else RUST,True,key=f"gene-{i}",font=MONO)
    for j,(o,t,label) in enumerate(types):
        d = part[o,t]
        code = state(d)
        tile(xs[j],y,code,78,f"tile-{i}-{j}")
        if code in ("full","rss"):
            paths.append((r,d,zh[o]+" · "+label))
    p.txt(1419,y+7,sum(v["base"]!="NA" for v in part.values()),21,SUB,False,"middle",f"can-{i}",EN)
    p.txt(1494,y+7,sum(v["strict"]=="1" for v in part.values()),22,INK,True,"middle",f"strict-{i}",EN)
    p.end()
p.line(75,782,1527,782,RULE,2)
p.note("14 条关系共有 21 个加严记录。15 个记录对应查阅路径，另 6 个记录的加严证据也保留在图中。",
       "末 3 行为待核关系。橙色叉号表示强反向，灰色斜线表示不可比。未列出的 44 组可能有基础支持，可在网页中展开查看。")
p.save(out,"G_types")

# H。每份样本各自取两种相关中较小者，共同检出率差再跨两种背景和两份样本取最小值。
require(len(paths)==15 and len({r["target"] for r,d,label in paths})==14, "入选组合")
p = Page(9,"H     /     两份样本","15 条入选记录的相关强度与共同检出率差",
         "每份样本取 Pearson 与 Spearman 中较小的系数。共同检出率差取两份样本、两种背景比较中的最小值，单位为百分点。")
p.txt(77,266,"靶基因",20,INK,True)
p.txt(299,266,"器官与类型",20,INK,True)
p.txt(548,251,"最少 metacell 数",18,SUB,True,"middle")
p.txt(501,286,"本组",18,SUB,True,"middle")
p.txt(599,286,"共检",18,SUB,True,"middle")
p.txt(823,250,"相关系数",19,INK,True,"middle")
p.dot(1012,245,6,TEAL)
p.txt(1026,252,"Rep1",19,TEAL,True,font=EN)
p.box(1097,239,12,12,BLUE)
p.txt(1117,252,"Rep2",19,BLUE,True,font=EN)
p.txt(1364,250,"共同检出率差",19,INK,True,"middle")
for k in range(5):
    x = 685+72*k
    p.txt(x,288,f"{(3+k)/10:.1f}",17,SUB,False,"middle",font=EN)
    p.line(x,300,x,909,RULE,1)
    x = 1200+60*k
    p.txt(x,288,k*10,17,SUB,False,"middle",font=EN)
    p.line(x,300,x,909,RULE if k!=1 else RUST,1,"", "5 4" if k==1 else "none")
p.line(72,303,1529,303)
for i,(r,d,label) in enumerate(paths):
    y = 328+i*39+13*(i>=12)
    colors = [TEAL,BLUE]
    vals = [min(float(d[a+"_pearson"]),float(d[a+"_spearman"])) for a in ("Rep1","Rep2")]
    gap = float(d["min_pp"])
    require(min(vals)>=.30 and max(vals)<=.70 and 10<=gap<=40, "图 H 坐标范围")
    coords = [685+(v-.3)*720 for v in vals]
    p.gene(r)
    color = RUST if r["first_review"]=="0" else INK
    p.txt(76,y+7,r["target"],21,color,True,key=f"gene-{i}",font=MONO)
    p.txt(299,y+7,label,19,INK,key=f"type-{i}")
    for j,(x,k) in enumerate([(501,"min_mc"),(599,"min_joint")]):
        p.txt(x,y+7,d[k],21,INK,False,"middle",f"{k}-{i}",EN)
    p.line(coords[0],y-3,coords[1],y+3,"#89a5ad",2.5)
    p.dot(coords[0],y-3,6.3,TEAL,f"r1-{i}",edge="white",width=1)
    p.box(coords[1]-5,y-2,10,10,BLUE,f"r2-{i}")
    for j,v in enumerate(vals):
        p.txt(1037+87*j,y+7,f"{v:.3f}",19,colors[j],True,"middle",f"v-{i}-{j}",EN)
    p.box(1200,y-7,6*gap,14,TEAL if r["path"]=="PARAMETER" else BLUE,f"gap-{i}")
    p.txt(1520,y+7,f"{gap:.2f}",20,INK,True,"end",f"pp-{i}",EN)
    p.end()
    if i==11:
        p.line(72,y+26,1527,y+26,SUB,1.5)
    else:
        p.line(72,y+19.5,1527,y+19.5,PALE,1)
p.note("前 12 行对应 11 条优先关系，末 3 行对应待核关系。虚线为加严判据的 10 个百分点门槛。",
       "本组和共检分别为两份样本中较小的组内 metacell 数与共同检出数。两个最小值可能来自不同样本，不要直接相除。")
p.save(out,"H_samples")
print("DONE 65D",len(edges),"edges",len(types),"types",len(paths),"records",out)
