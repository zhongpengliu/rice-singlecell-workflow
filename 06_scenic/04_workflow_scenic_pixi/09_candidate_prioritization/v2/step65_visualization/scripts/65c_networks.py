"""65C。分别画 14 条和 11 条有向候选关系。目标编号完整保留，右端标出查阅依据所在组。"""
from collections import defaultdict
from graphics65 import Page, G, read, review, output, require, TEAL, BLUE, RUST, INK, SUB, RULE, MINT, ICE, WARM, MONO, EN

out = output("networks")
all_rows = review()
first = [r for r in all_rows if r["first_review"]=="1"]
# 只连向该路径实际满足的器官与原始类型。同一基因对可能对应两个组。
def groups(r):
    field = "all_27_types" if r["path"]=="PARAMETER" else "strict_rss_types"
    return r[field].split("|")


labels = {"Culm=Vascular_cylinder":("茎秆","维管柱","Vascular_cylinder"),
          "Culm=Procambium":("茎秆","原形成层","Procambium"),
          "Root=Vascular_cylinder":("冠根","维管柱","Vascular_cylinder"),
          "Root=Exodermis":("冠根","外皮层","Exodermis"),
          "Root=Root_cap":("冠根","根冠","Root_cap")}
require({k for r in all_rows for k in groups(r)}==set(labels), "网络所在组")
require(sum(len(groups(r)) for r in first)==12, "优先组合数")
out.mkdir(parents=True)


def sources(p, rows, ys):
    """按 TF 汇集左端点，返回每条边的起点。"""
    spans = defaultdict(list)
    for r,y in zip(rows,ys):
        spans[r["TF"]].append(y)
    origin = {}
    for idx,(tf,series) in enumerate(spans.items()):
        center = (min(series)+max(series))/2
        h = 70 if len(series)==1 else 96
        p.box(73,center-h/2,260,h,INK,radius=10)
        p.txt(203,center-3,tf,23,"#ffffff",True,"middle",f"tf-{idx}",MONO)
        p.txt(203,center+25,f"{len(series)} 条关系",17,"#c9e7e2",False,"middle",f"tf-n-{idx}")
        for j,y in enumerate(series):
            origin[y] = center+(j-(len(series)-1)/2)*6
    return origin


def arrow(p, i, y0, x, y, color, held=False):
    # 手工三角形保证 SVG、PDF、PNG 的方向标记一致。
    path = f"M333 {y0} C420 {y0} {x-110} {y} {x-13} {y}"
    p.path(path,color,2.8,f"link-{i}",dash="9 6" if held else "none")
    p.path(f"M{x-15} {y-6} L{x-2} {y} L{x-15} {y+6} Z",color,1,f"arrow-{i}",color)


p = Page(6,"E     /     重点网络","14 条重点关系连接 3 个 TF 与 14 个靶基因",
         "箭头由 TF 指向候选靶基因。实线表示优先查阅，虚线表示暂缺同层参考。箭头不区分激活或抑制。")
for x,name in [(75,"转录因子"),(529,"靶基因"),(827,"进入路径"),(1037,"路径对应的细胞类型"),(1331,"参考数"),(1442,"查阅")]:
    p.txt(x,254,name,19,SUB,True)
p.line(72,272,1528,272)
ys = [305+42*i+18*(i>=10)+18*(i>=11) for i in range(14)]
start = sources(p,all_rows,ys)
for i,(r,y) in enumerate(zip(all_rows,ys)):
    param = r["path"]=="PARAMETER"
    hold = r["first_review"]=="0"
    color = RUST if hold else TEAL if param else BLUE
    p.gene(r)
    arrow(p,i,start[y],516,y,color,hold)
    p.box(516,y-17,264,34,WARM if hold else MINT if param else ICE,radius=5)
    p.txt(648,y+8,r["target"],22,INK,True,"middle",f"gene-{i}",MONO)
    p.txt(829,y+7,"参数稳定" if param else "双榜保留",20,TEAL if param else BLUE,True,key=f"path-{i}")
    locs = [labels[k] for k in groups(r)]
    label = locs[0][0]+" · "+"、".join(x[1] for x in locs)
    p.txt(1037,y+7,label,20,INK,key=f"where-{i}")
    p.txt(1364,y+8,r["expr_n_reference"],23,color,True,"middle",f"refs-{i}",EN)
    p.txt(1442,y+7,"待核" if hold else "先查",20,color,True,key=f"tag-{i}")
    p.end()
    if i in (9,10):
        p.line(518,y+30,1527,y+30)
pending = [r for r in all_rows if r["first_review"]=="0"]
require(len(pending)==3 and len({r["TF"] for r in pending})==1
        and all(r["final_grade"]=="G1" for r in pending)
        and sum(r["strong_opposite_types"] not in ("NONE","NA") for r in pending)==1, "待核关系")
p.note(f"3 条待核关系均来自 {pending[0]['TF']}，仍属 G1。其中 1 条在其他细胞类型出现强反向。",
       "参考数为第 63 步同一 TF、同一表达匹配层中的参考关系数。缺少合适参考不等于缺少 DAP-seq 结合证据。")
p.save(out,"E_review")

# F。中间的靶基因节点只出现一次。连到右侧组别的线不带箭头。
p = Page(7,"F     /     优先网络","11 条优先关系对应 4 个器官与细胞类型组合",
         "左侧箭头表示候选调控方向。右侧连线指向满足查阅条件的组别。绿色表示参数稳定，蓝色表示两套 RSS 均保留。")
for x,name in [(75,"转录因子"),(568,"优先查阅的靶基因"),(1153,"进入查阅路径的组别")]:
    p.txt(x,252,name,19,SUB,True)
p.line(72,268,1528,268)
ys = [307+55*i+30*(i==10) for i in range(11)]
start = sources(p,first,ys)
destinations = defaultdict(list)
for i,r in enumerate(first):
    for key in groups(r):
        destinations[key].append(i)
centers = {k:sum(ys[i] for i in ix)/len(ix) for k,ix in destinations.items()}
for j,(k,indices) in enumerate(destinations.items()):
    org,cell,raw = labels[k]
    y = centers[k]
    param = first[indices[0]]["path"]=="PARAMETER"
    color = TEAL if param else BLUE
    p.box(1150,y-48,374,96,MINT if param else ICE,radius=10)
    p.box(1150,y-35,5,70,color)
    p.txt(1176,y-5,org+" · "+cell,23,INK,True,key=f"cell-{j}")
    p.txt(1176,y+26,raw,19,SUB,key=f"raw-{j}",font=EN)
    p.txt(1489,y+11,len(indices),33,color,True,"end",f"cell-n-{j}",EN)
for i,(r,y) in enumerate(zip(first,ys)):
    param = r["path"]=="PARAMETER"
    color = TEAL if param else BLUE
    p.gene(r)
    arrow(p,i,start[y],564,y,color)
    p.box(564,y-21,310,42,MINT if param else ICE,radius=8)
    p.txt(719,y+9,r["target"],24,INK,True,"middle",f"gene-{i}",MONO)
    for k in groups(r):
        ids = destinations[k]
        end = centers[k]+(ids.index(i)-(len(ids)-1)/2)*10
        p.path(f"M874 {y} C971 {y} 1026 {end} 1150 {end}",color,2.7,
               f"where-{i}-{list(destinations).index(k)}")
    p.end()
p.note("一个靶基因在冠根外皮层和根冠均达标，因此 11 条关系对应 12 个组别记录。右侧数字按组统计。",
       "优先查阅要求有同层参考且未见强反向。11 条关系只涉及 2 个 TF，不能当作 11 次独立生物学验证。")
p.save(out,"F_first")
print("DONE 65C",len(all_rows),"review edges",len(first),"priority edges",len(destinations),"contexts",out)
