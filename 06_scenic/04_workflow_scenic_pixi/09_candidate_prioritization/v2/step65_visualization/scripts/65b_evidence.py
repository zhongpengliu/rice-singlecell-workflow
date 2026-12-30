"""65B。7 个 TF 的证据和分组查阅路径。查看 evidence/运行名/C、D 图。"""
from graphics65 import Page, G, read, require, output, TEAL, BLUE, INK, SUB, RULE, PALE, RUST, MINT, ICE, GRADES, EN, MONO

out = output("evidence")
focus = read(G/"robust.tsv")
tf = sorted([r for r in read(G/"by_tf.tsv") if int(r["focus"])],key=lambda r:-int(r["focus"]))
groups = [row for row in read(G/"by_group.tsv") if int(row["strict"])]
require(len(focus)==187 and len(tf)==7 and sum(int(q["focus"]) for q in tf)==187, "重点关系分母")
require(len(groups)==10 and sum(int(g["strict"]) for g in groups)==52, "加严组别")
out.mkdir(parents=True)

# C。条形长度表示关系数，旁边按相同顺序给出准确计数。
p = Page(4, "C     /     TF 分布", "7 个 TF 中，两个就占了 127 条稳健关系",
         "按各 TF 的稳健关系数降序展示。彩色条按最终档位分段，右侧三列可与这些档位重叠。")
p.txt(76,262,"TF 与模型",19,SUB,True)
p.txt(322,262,"总数",19,SUB,True,"end")
for j in [0,18,36,54,72]:
    x = 364+j*6
    p.txt(x,262,j,18,SUB,False,"middle",font=EN)
    p.line(x,287,x,901,PALE,2)
for j,(tag,color) in enumerate(GRADES.items()):
    x = 865+78*j
    p.box(x-22,227,44,7,color)
    p.txt(x,266,tag,22,INK,True,"middle",font=EN)
for x,txt in zip((1290,1390,1490),("匹配","强反向","先查")):
    p.txt(x,262,txt,19,SUB,True,"middle")
p.line(72,282,1528,282)
for i,r in enumerate(tf):
    name = r["TF"]
    rows = [e for e in focus if e["TF"]==name]
    n = len(rows)
    require(n==int(r["focus"]) and sum(int(r[t]) for t in GRADES)==n,name)
    y = 326+i*88
    p.txt(76,y-1,name,22,INK,True,key=f"tf-{i}",font=MONO)
    model = "常规" if rows[0]["model_status"]=="REGULAR" else "边界"
    test = "通过" if rows[0]["tf_pos_p1_pass"]=="1" else "未通过"
    p.txt(78,y+27,f"{model}拟合   ·   位置检验{test}",17,SUB,key=f"model-{i}")
    p.txt(322,y+10,n,29,INK,True,"end",f"n-{i}",EN)
    xx = 364
    for j,(tag,color) in enumerate(GRADES.items()):
        k = int(r[tag])
        if k:
            p.box(xx,y-14,6*k,28,color,f"seg-{i}-{tag}")
            xx += 6*k
        p.txt(865+78*j,y+9,k,24,INK if k else "#72868b",False,"middle",f"n-{i}-{tag}",EN)
    for j,(k,color) in enumerate(zip(("matched_focus","strong_opposite","first_review"),(TEAL,RUST,BLUE))):
        p.txt(1290+100*j,y+9,r[k],25,color if int(r[k]) else SUB,True,"middle",f"{k}-{i}",EN)
    p.line(72,y+44,1528,y+44)
# 从本批的分 TF 表取名，同时核对 187 条关系中的实际成员数量。
leader = max(tf, key=lambda r: int(r["first_review"]))
selected = [row["TF"] for row in focus if row["first_review"]=="1"]
require(len(selected)==11 and selected.count(leader["TF"])==int(leader["first_review"])==10, "优先 TF 分布")
p.note(f"11 条先查关系中，10 条来自 {leader['TF']}。若要比较不同 TF，应同时查看其余 6 个 TF 的证据分布。",
       "187 条中，140 条对应常规模型，47 条对应边界拟合。位置检验以 TF 为单位，不能解释为某个靶基因通过了显著性检验。")
p.save(out,"C_factors")

# D。左侧按关系去重，右侧逐组计数，不能将两个分母相加。
p = Page(5, "D     /     查阅路径", "两条路径共选出 14 条关系，其中 11 条可优先查阅",
         "左侧以关系为单位，右侧以关系与组别的组合为单位。同一关系若在两个组达标，右侧会出现两次。")
selected = read(G/"review.tsv")
require(len(selected)==14 and {x["path"] for x in selected}=={"PARAMETER","RSS"}, "查阅路径和交集")
p.txt(74,265,"41 条加严关系的去向",28,INK,True,key="cohort-title")
p.line(74,287,633,287)
p.line(664,239,664,911,RULE,2)
p.txt(703,265,"52 条加严记录分布在 10 个组",28,INK,True,key="group-title")
p.line(701,287,1528,287)
for i,(mode,name,detail,tint,color) in enumerate([
        ("PARAMETER","参数稳定","同一组满足全部 27 个表达设置",MINT,TEAL),
        ("RSS","两套 RSS 均保留","加严命中，器官榜与类型榜均稳定",ICE,BLUE)]):
    y = 325+i*207
    pool = [r for r in selected if r["path"]==mode]
    k = sum(int(r["first_review"]) for r in pool)
    p.box(74,y,558,177,tint,radius=8)
    p.txt(99,y+42,name,25,color,True)
    p.txt(99,y+82,detail,20,SUB)
    p.txt(100,y+144,len(pool),49,color,True,key=f"path-{i}",font=EN)
    p.txt(151,y+140,"条进入",20)
    p.line(254,y+126,361,y+126,color,2)
    p.path(f"M351 {y+118} l11 8 l-11 8",color,2.5)
    p.txt(397,y+144,k,49,color,True,key=f"first-{i}",font=EN)
    p.txt(448,y+140,"条先查",20)
p.txt(74,770,"其余 27 条未进入这两条路径。",23,INK,True,key="outside")
p.txt(74,820,"8 条与 6 条在本批没有重叠。",21,SUB)
p.txt(74,864,"3 条 G1 缺少同层参考，仍保留原档位。",21,RUST)
for x,t,a in [(705,"器官与细胞类型","start"),(1033,"可比","end"),(1070,"加严命中数","start"),
              (1335,"总数","middle"),(1417,"27 项","middle"),(1500,"双榜","middle")]:
    p.txt(x,330,t,18,SUB,True,a)
cn = {"Culm":"茎秆","Root":"冠根","SP":"幼穗"}
for i,g in enumerate(groups):
    y = 378+54*i
    n,u,v = [int(g[c]) for c in ("strict","all_27","strict_rss")]
    p.txt(705,y+7,cn[g["organ"]],18,SUB,False,key=f"organ-{i}")
    p.txt(769,y+7,g["cell_type"],21,INK,False,key=f"type-{i}",font=EN)
    p.txt(1033,y+7,g["comparable"],21,SUB,False,"end",f"total-{i}",EN)
    p.box(1070,y-9,22*n,18,"#c2d3d5",f"strict-{i}")
    if u+v:
        p.box(1070,y-9,22*(u+v),18,TEAL if u else BLUE,f"subset-{i}")
    for j,(value,color) in enumerate([(n,INK),(u,TEAL),(v,BLUE)]):
        p.txt(1335+82*j,y+8,value,22,color if value else SUB,bool(value),"middle",f"cell-{i}-{j}",EN)
    p.line(702,y+27,1528,y+27)
p.note("参数稳定路径有 8 个组别记录。双榜路径有 7 个组别记录，按 TF 与靶基因去重后是 6 条关系。",
       "双榜指该 Regulon 在器官榜和跨器官合并的细胞类型榜中均稳定保留前 10。先查还要求有同层参考且未见强反向。")
p.save(out,"D_paths")
print("DONE 65B",len(tf),"TFs",len(groups),"groups",out)
