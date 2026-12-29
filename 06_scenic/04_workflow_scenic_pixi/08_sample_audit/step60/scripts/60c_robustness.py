"""60C  比较组成、权重与排名。查看 robustness/运行名/E、F、G。"""
import pandas as pd
from panel import Page, table, output, ORGANS, INK, MUTED, TEAL, BLUE, RED, GRAY, PALE, PEACH, LIGHT

out = output("robustness")
diff = table("step59/differences/rice/by_organ.tsv").sort_values("cell_tv",ascending=False)
shares = table("step59/differences/rice/by_type.tsv")
auc = table("step59/activity/rice/by_organ.tsv").set_index("organ")
summary = table("step59/review/rice/summary.tsv").set_index("scenario")
groups = table("step59/review/rice/by_group.tsv").set_index(["grouping","group"])
top = table("step59/review/rice/top10.tsv").sort_values(["grouping","group","rank"])
assert len(diff)==8 and set(diff.organ)==set(auc.index)==set(ORGANS)
assert len(groups)==39 and len(top)==390 and not top.duplicated(["grouping","group","rank"]).any()
assert (auc.n_regulons==139).all() and (summary.top6==6).all()

# 左侧 TV 使用 0 至 1 的比例。右侧比较同一批非恒定 Regulon 的平均绝对差。
p = Page(6, "图 E     /     第 59 步", "冠根两份样本的细胞组成差异最大",
         "总变差距离 TV 为各类型占比绝对差之和的一半，范围为 0 至 1。右侧比较两份重复间 139 个 Regulon 的平均绝对差。")
p.text(62,242,"细胞组成差异",26,INK,True)
for x,c,label in [(451,TEAL,"原始细胞"),(638,BLUE,"metacell")]:
    p.box(x,226,22,16,c)
    p.text(x+34,242,label,20,MUTED)
p.text(855,242,"活性平均绝对差（AUC）",26,INK,True)
p.line(814,225,814,783)
for x,s in [(62,"器官"),(212,"横轴范围 0 至 0.35"),(633,"细胞 TV"),(770,"聚合 TV"),
            (986,"原方案"),(1189,"类型等权后"),(1378,"相对变化")]:
    p.text(x,302,s,19,MUTED,anchor="start" if x<400 else "end")
for j,r in enumerate(diff.itertuples()):
    y = 353+j*53
    k = r.organ
    z = auc.loc[k]
    delta = z.type_equal_gap_mae/z.rep_gap_mae-1
    if k=="Root":
        p.box(55,y-27,1334,52,PALE)
    p.text(62,y+7,ORGANS[k],21,INK,True)
    for offset,x,v,c,tag in [(-16,633,r.cell_tv,TEAL,"cell"),(3,770,r.mc_tv,BLUE,"mc")]:
        p.box(212,y+offset,305,12,LIGHT)
        p.box(212,y+offset,305*v/.35,12,c,k+"-"+tag+"-bar")
        p.text(x,y+7,f"{v:.4f}",21,c,True,"end",k+"-"+tag,True)
    for x,v,tag in [(986,z.rep_gap_mae,"raw"),(1189,z.type_equal_gap_mae,"equal")]:
        p.text(x,y+7,f"{v:.6f}",22,INK,False,"end",k+"-"+tag,True)
    p.text(1378,y+7,f"{delta:+.1%}",22,RED if delta>0 else TEAL,True,"end",k+"-change",True)
root = shares.query("organ == 'Root' and cell_type == 'Epidermis'").iloc[0]
p.text(62,785,"原方案按 metacell 等权。类型等权时，先对每份样本内各类型求平均活性，再让各类型权重相同。",19,MUTED)
p.note(f"冠根表皮细胞占比从 Rep1 的 {root.cell_share1:.2%} 降至 Rep2 的 {root.cell_share2:.2%}，相差 {abs(root.cell_change_pp):.2f} 个百分点。",
       "等权后冠根的活性差异缩小，旗叶的差异增大。权重改变了所比较的群体，不能把差异变化解释成因果贡献。")

# 六种主对照和一个补充方案按各自可比的组数计分。另在共同分母上核对变化。
tests = {"sample_equal":"样本等权", "type_equal":"类型等权", "no_flag":"排除旗叶",
         "known":"排除未知类型", "min3":"每份至少 3 个 metacell",
         "combined":"合并三项排除条件", "six_organs":"六器官补充对照"}
f = Page(7, "图 F     /     第 35、39、59 步", "样本等权后，原 RSS 前 10 仅有一个条目跌出",
         "左侧为第 35 步按跨器官标准差选出的入图名单。右侧为第 39 步各组的特异性排名，条目按分组与 Regulon 联合计数。")
f.text(62,244,"改变权重或纳入范围",25,INK,True)
f.text(450,244,"入图名单",25,INK,True)
f.text(783,244,"原 RSS 前 10 保留情况",25,INK,True)
for x,t in [(62,"单项对照"),(488,"前 6"),(640,"前 30"),(834,"保留比例"),(1231,"保留数 / 可比数"),(1378,"保留率")]:
    f.text(x,302,t,19,MUTED,anchor="start" if x==62 else "end")
assert set(summary.index)==set(tests)
for i,(k,label) in enumerate(tests.items()):
    z = summary.loc[k]
    n = 10*int(z.groups)
    share = z.common_top10/n
    y = 357+i*56 + (14 if i==6 else 0)
    if i==6:
        f.box(55,y-35,1334,49,LIGHT)
    f.text(62,y,label,21,INK,i<2)
    for x,key,t in [(488,"top6",6),(640,"top30",30)]:
        f.text(x,y,f"{int(z[key])} / {t}",22,INK,True,"end",k+"-"+key,True)
    f.box(756,y-19,290,19,GRAY)
    f.box(756,y-19,290*share,19,TEAL if i<6 else BLUE,k+"-bar")
    f.text(1231,y,f"{int(z.common_top10)} / {n}",22,INK,True,"end",k+"-kept",True)
    f.text(1378,y,f"{share:.1%}",22,TEAL if i<6 else BLUE,True,"end",k+"-pct",True)
f.line(697,221,697,661)
f.text(62,761,"小组对照按器官和类型成对排除。任一重复不足 3 个 metacell，则两份均排除该类型。三项合并还排除旗叶与未知类型。",19,MUTED)
f.text(62,794,"六器官对照仅排除分蘖芽和种子，未纳入下页的八项主对照。各行分母随保留的分组而变。",19,MUTED)
eligible = top[top.n_available==8]
n1,n2 = [(eligible["rank_"+k]>10).sum() for k in ["sample_equal","type_equal"]]
assert len(eligible)==360 and n1==1 and n2==51
f.note(f"限定同一批 360 个可比条目，样本等权时有 {n1} 个跌出前 10，类型等权时有 {n2} 个跌出。",
       "类型等权提高了稀有类型的相对权重。排除整组还会改变排名的比较背景，建议同时保留原榜和对照结果。")

# 每一格固定为原始名次，不在对照内重新排序。NA 不能算作跌出。
g = Page(8, "图 G     /     第 59 步", "原前 10 中，277 个条目在八项对照下始终入榜",
         "八项包括两份重复各自组成的图谱和图 F 的前六项。每行从左到右依次为原第 1 至 10 名。右栏数字为保留个数。")
g.box(62,221,17,17,TEAL)
g.text(92,238,"始终入榜 277",19,INK,True)
g.dot(325,230,8,RED)
g.text(346,238,"至少一次跌出 83",19,INK,True)
g.box(623,227,17,6,MUTED)
g.text(651,238,"无法比较 30",19,INK,True)
g.text(1378,238,"双份 = 两份重复均保留    ｜    全部 = 八项均保留",19,MUTED,anchor="end")
order = [("organ",k) for k in ORGANS] + sorted(k for k in groups.index if k[0]=="cell_type")
assert set(order)==set(groups.index) and top.kept10.value_counts().to_dict()=={True:277,False:83}
for x in [62,746]:
    g.text(x,283,"器官 / 细胞类型" if x==62 else "细胞类型",18,MUTED)
    for i in range(10):
        g.text(x+282+i*23,283,i+1,17,MUTED,anchor="middle",latin=True)
    for dx,label in [(565,"双份"),(630,"全部")]:
        g.text(x+dx,283,label,18,MUTED,anchor="end")
g.line(718,262,718,801)
for i,(kind,k) in enumerate(order):
    x = 62 if i<20 else 746
    y = 310 + (i%20)*25
    u = top[(top.grouping==kind)&(top.group==k)]
    z = groups.loc[(kind,k)]
    assert u["rank"].tolist()==list(range(1,11))
    assert u.kept10.count()==z.evaluable10 and (u.kept10.count()==0 or u.kept10.sum()==z.kept10)
    if kind=="organ":
        g.box(x-4,y-16,645,24,PALE)
    elif i%2==0:
        g.box(x-4,y-16,645,24,LIGHT)
    g.text(x+2,y+3,k,18,INK,kind=="organ",key="name-"+k,latin=True)
    for j,value in enumerate(u.kept10):
        pos = x+282+j*23
        key = f"rg-{k}-{j+1}"
        if pd.isna(value):
            g.box(pos-7,y-6,14,5,MUTED,key)
        elif value:
            g.box(pos-7,y-11,14,14,TEAL,key)
        else:
            g.dot(pos,y-4,7,RED,key)
    valid = z.evaluable10>0
    g.text(x+565,y+3,int(z.both10),18,INK,False,"end","both-"+k,True)
    g.text(x+630,y+3,int(z.kept10) if valid else "NA",18,TEAL if valid else MUTED,True,"end","all-"+k,True)
g.note("两份重复均保留 337 / 390。八项均可比较的 360 个条目中，277 个始终保留，占 76.94%。",
       "Flag_Leaf、Bud_axis 和 Unknown 在至少一项对照中整组缺失，30 个条目记为 NA。绿色底纹标示器官。")

out.mkdir(parents=True)
p.save(out,"E_composition")
f.save(out,"F_settings")
g.save(out,"G_ranks")
print("PASS 60C",out,"8 organs, 7 pooled settings, 390 rank positions. 请区分 NA 与落榜。")
