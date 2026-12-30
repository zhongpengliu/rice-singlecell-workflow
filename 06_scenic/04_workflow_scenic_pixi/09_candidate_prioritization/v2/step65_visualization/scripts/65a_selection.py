"""65A。筛选路径和 187 条分级分布。参数为新运行名。查看 selection/运行名/A、B 图。"""
from graphics65 import Page, G, E, read, output, require, TEAL, BLUE, RUST, INK, SUB, RULE, PALE, MINT, EN

out = output("selection")
all_edges = read(E/"all_edges.tsv")
focus = read(G/"robust.tsv")
require(len({(r["TF"], r["target"]) for r in all_edges}) == len(all_edges) == 19424, "候选主键")
require({(x["TF"], x["target"]) for x in all_edges if x["binding"] == "P1_ALL_96"}
        == {(r["TF"], r["target"]) for r in focus} and len(focus) == 187, "重点集合")
out.mkdir(parents=True)

# A。每一项在上一项内筛选。条长统一表示本层占上一层的百分比。
stages = [
    ("网络候选关系", lambda r: r["TF"] != r["target"], "起始集合"),
    ("有可比较的结合实验", lambda r: r["dap_status"] not in ("NO_ASSAY","OUT_OF_SCOPE"), "没有匹配实验"),
    ("启动子与峰区间相交", lambda r: r["dap_status"] != "NO_OVERLAP", "未见相交"),
    ("多个样本有启动子内峰顶", lambda r: r["dap_status"] == "SUMMIT_MULTI", "单峰顶或仅区间"),
    ("获得同板信号支持", lambda r: r["dap_grade"] in ("P1","P2","P3","P4"), "信号条件不足"),
    ("跨板峰对达标并唯一归属", lambda r: r["dap_grade"] in ("P1","P2"), "P3 或 P4"),
    ("均高于同板最高对照", lambda r: r["dap_grade"] == "P1", "P2"),
    ("共同位点距两峰顶均 ≤ 50 bp", lambda r: r["near50"] == "1", "不满足位置条件"),
    ("96 项结合设置均命中", lambda r: r["stability_flag"] == "ALL_96", "未满 96 项命中")]
p = Page(2, "A     /     结合证据", "19,424 条候选中，187 条通过全部结合设置",
         "按 TF 与靶基因组合去重。每一行都沿用上一行的集合，条形长度表示本层保留率。")
for x, label, a in [(78,"筛选条件","start"),(618,"关系数","end"),(681,"占上一层比例","start"),
                    (1242,"未进入本层","end"),(1278,"原因","start")]:
    p.txt(x,252,label,19,SUB,True,a)
p.line(72,269,1528,269)
keep = all_edges
for i,(name,rule,loss) in enumerate(stages):
    old = len(keep)
    keep = [r for r in keep if rule(r)]
    n = len(keep)
    y = 305+i*71
    last = i == len(stages)-1
    if last:
        p.box(70,y-34,1460,68,MINT)
    else:
        p.line(73,y+35,1527,y+35)
    p.txt(88,y+8,f"{i+1:02}",20,TEAL,True,font=EN)
    p.txt(150,y+8,name,23,INK,last,key=f"stage-{i}")
    p.txt(618,y+10,f"{n:,}",31,TEAL if last else INK,True,"end",f"count-{i}",EN)
    if i:
        p.box(681,y-8,300,16,"#e6eeee")
        p.box(681,y-8,300*n/old,16,TEAL if last else BLUE,f"bar-{i}")
        p.txt(1093,y+9,f"{100*n/old:.1f}%",24,INK,True,"end",f"rate-{i}",EN)
        p.txt(1242,y+8,f"{old-n:,}",23,SUB,False,"end",f"lost-{i}",EN)
    else:
        p.txt(682,y+7,"140 个 TF，10,554 个不同靶基因",21,SUB)
    p.txt(1278,y+8,loss,20,SUB)
require(len(keep)==187, "结合筛选")
p.note("首轮有 17,425 条缺少匹配实验。它们仍在全量表中，不能当作阴性对照。",
       "187 条占全部候选的 0.96%，占有可比实验关系的 9.35%。96 种设置复用同一批结合数据。")
p.save(out,"A_selection")

# B。一个标记代表一条关系。先按背景匹配、再按强反向整理，层内保留原查阅顺序。
p = Page(3, "B     /     表达与匹配", "187 条稳健关系中，41 条满足加严表达条件",
         "各档互斥。G1 和 G2 合计 41 条，加入 G3 后共有 153 条基础命中。每个圆点代表一条关系。")
p.dot(88,250,9,TEAL)
p.txt(110,257,"已匹配参考",20)
p.dot(312,250,9,"white",edge=SUB)
p.txt(335,257,"无同层参考",20)
p.dot(535,250,9,RUST,edge=RUST)
p.path("M529 244 L541 256 M529 256 L541 244","white",3.3)
p.dot(561,250,9,"white",edge=RUST)
p.path("M555 244 L567 256 M555 256 L567 244",RUST,3.3)
p.txt(584,257,"强反向",20)
p.line(757,250,776,250,SUB,3)
p.txt(790,257,"无法评估",20)
p.txt(1528,257,"强反向与匹配可同时出现",20,SUB,False,"end")
p.line(72,278,1528,278)
p.txt(84,313,"表达档位",19,SUB,True)
p.txt(359,313,"逐条关系",19,SUB,True)
for x,label in zip([1014,1130,1255,1377,1494],["总数","已匹配","无参考","强反向","优先查阅"]):
    p.txt(x,313,label,19,SUB,True,"middle")
grades = [("G1","全部 27 项满足",366),("G2","其余加严命中",454),("G3","仅基础命中",603),
          ("G4","可比但未命中",754),("GU","没有可比组",850)]
for (tag,name,y),border in zip(grades,[406,508,699,807,901]):
    items = [r for r in focus if r["final_grade"]==tag]
    items.sort(key=lambda r: (r["expr_match_status"],int(r["strong_opposite_groups"])>0,int(r["review_order"])))
    p.txt(83,y+10,tag,29,TEAL if tag in ("G1","G2") else INK,True,font=EN)
    p.txt(159,y+8,name,22)
    p.line(72,border,1528,border)
    for j,r in enumerate(items):
        cx,cy = 369+21*(j%28), y+22*(j//28)-11*((len(items)-1)//28)
        key = "edge-"+r["review_order"]
        color = TEAL if r["expr_match_status"]=="MATCHED" else "#ffffff"
        if tag=="GU":
            p.line(cx-8,cy,cx+8,cy,SUB,3,key)
        else:
            p.dot(cx,cy,7.7,color,key,TEAL if color==TEAL else SUB,1.7)
        if int(r["strong_opposite_groups"]):
            p.dot(cx,cy,8.6,RUST if color==TEAL else "#ffffff",edge=RUST,width=1.7)
            p.path(f"M{cx-5} {cy-5} l10 10 M{cx-5} {cy+5} l10 -10",
                   "#ffffff" if color==TEAL else RUST,2.6,"strong-"+r["review_order"])
    values = [len(items),sum(r["expr_match_status"]=="MATCHED" for r in items),
              sum(r["expr_match_status"]=="NO_REFERENCE" for r in items),
              sum(int(r["strong_opposite_groups"])>0 for r in items),sum(int(r["first_review"]) for r in items)]
    for j,(cx,v) in enumerate(zip([1014,1130,1255,1377,1494],values)):
        p.txt(cx,y+10,v,30 if j==0 else 26,(INK,TEAL,SUB,RUST,BLUE)[j],True,"middle",f"{tag}-{j}",EN)
p.note("156 条有同层参考，30 条没有相近参考，1 条无法评估。匹配状态不改变 G1 至 G4 的表达分档。",
       "23 条出现强反向，其中 19 条已经匹配。强反向表示两份样本在某个可比组方向相反，且四个相关系数的绝对值均至少为 0.30。")
p.save(out,"B_grades")
print("DONE 65A",len(all_edges),"candidates",len(focus),"focus",out)
