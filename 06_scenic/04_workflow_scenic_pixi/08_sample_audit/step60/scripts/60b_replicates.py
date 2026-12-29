"""60B  两份样本活性的一致性和方差模型。查看 replicates/运行名/C、D。"""
import pandas as pd
from panel import Page, table, output, ORGANS, TEAL, BLUE, RED, INK, MUTED, GRAY, LIGHT, PALE, PEACH

out = output("replicates")
pairs = table("step58/pairs/rice/pairs.tsv")
reg = table("step58/pairs/rice/regulons.tsv").query("variable == True")
v = table("step58/review/rice/variance.tsv")
models = table("step58/review/rice/counts.tsv").set_index(["design","method"])
sens = table("step58/review/rice/sensitivity.tsv").dropna(subset=["sample_zero"])
assert len(pairs)==56 and not pairs.duplicated(["organ","cell_type"]).any()
assert len(reg)==len(sens)==139 and v.regulon.nunique()==len(v)==140
assert pairs.spearman.between(0.92,1).all() and (pairs.n_regulons==139).all()

# 每个器官画各类型的最小、中位和最大相关。右侧改为逐个 Regulon 比较。
p = Page(4, "图 C     /     第 58 步", "两份重复的活性谱相近，单个 Regulon 的一致性差别较大",
         "同一器官内按原始细胞类型配对。每一对比较 139 个非恒定 Regulon 的平均活性排序，共 56 对。")
p.text(62,245,"各器官内的 Spearman 相关",26,INK,True)
p.line(565,237,637,237,TEAL,4)
p.dot(601,237,8,TEAL)
p.text(652,245,"范围与中位数",19,MUTED)
p.text(62,304,"器官",19,MUTED)
p.text(213,304,"配对数",19,MUTED,anchor="end")
p.text(800,304,"最低值",19,MUTED,anchor="end")
for i in range(5):
    x = 272+i*101
    p.line(x,324,x,742)
    p.text(x,304,f"{0.92+i*.02:.2f}",19,MUTED,anchor="middle",latin=True)
for j,(k,label) in enumerate(ORGANS.items()):
    sub = pairs.loc[pairs.organ==k,"spearman"]
    y = 351+53*j
    lo,mid,hi = [272+(z-.92)*5050 for z in (sub.min(),sub.median(),sub.max())]
    p.text(62,y+7,label,21,INK,True)
    p.text(213,y+7,len(sub),21,MUTED,False,"end",k+"-n",True)
    p.line(lo,y,hi,y,TEAL,4)
    for x in [lo,hi]:
        p.line(x,y-8,x,y+8,TEAL,3)
    p.dot(mid,y,8,TEAL,k+"-median")
    p.text(800,y+7,f"{sub.min():.4f}",21,INK,True,"end",k+"-min",True)
p.text(62,776,"线段表示该器官内各类型的最小值到最大值。",19,MUTED)
p.line(837,224,837,783)
p.text(872,245,"换一个比较方向",26,INK,True)
for x,title in [(873,"比较对象"),(1236,"中位数"),(1378,"最低值")]:
    p.text(x,305,title,19,MUTED,anchor="start" if x<900 else "end")
stats = [("56 对活性谱",pairs.spearman),("剔除双零后",pairs.spearman_nonzero),
         ("139 个 Regulon",reg.spearman),("器官内中心化后",reg.centered_spearman)]
for i,(label,values) in enumerate(stats):
    y = 360+60*i
    p.line(873,y-39,1378,y-39)
    p.text(873,y,label,21,INK,i%2==0)
    for x,k,z in [(1236,"mid",values.median()),(1378,"min",values.min())]:
        p.text(x,y,f"{z:.4f}",23,TEAL if i<2 else BLUE,True,"end",f"{k}-{i}",True)
p.box(871,593,507,175,LIGHT)
p.text(895,636,"单个 Regulon 如何比较",22,INK,True)
p.text(895,678,"对同一个 Regulon，比较两份重复在",20,MUTED)
p.text(895,711,"56 个组合上的排序。中心化时，分别",20,MUTED)
p.text(895,744,"减去该重复在各器官内的类型均值。",20,MUTED)
assert reg.loc[reg.spearman.idxmin(),"regulon"]=="LOC_Os01g17000(+)" and reg.positive_mc[reg.spearman.idxmin()]==27
p.note("LOC_Os01g17000(+) 的跨组合相关最低，为 0.4106，仅 27 个 metacell 有非零信号。",
       "双零指两份样本中该 Regulon 的平均活性均为零。各组合共享样本，相关系数只作描述。")

# 逐个 ID 做交叉表。边界与未收敛分别统计，全零行不参加拟合。
counts = pd.crosstab(v.old_status,v.status)
assert v.status.value_counts().to_dict()=={"REGULAR":68,"BOUNDARY":71,"CONSTANT":1}
assert v.loc[v.status=="BOUNDARY","boundary"].str.contains("sample").all()
d = Page(5, "图 D     /     第 38、58 步", "按 16 个样本 ID 复拟后，71 个模型出现边界估计",
         "旧模型跨器官复用 Rep1、Rep2。主模型按样本 ID 估计随机截距，使用 bobyqa 复拟。1 个全零 Regulon 单列。")
d.text(62,246,"原模型的 139 个拟合去了哪里",25,INK,True)
d.text(795,246,"分组与优化设置的影响",25,INK,True)
for x,title in [(62,"第 38 步"),(270,"原数"),(567,"主模型常规"),(705,"主模型边界")]:
    d.text(x,307,title,19,MUTED,anchor="start" if x==62 else "end")
for i,(k,label) in enumerate([("REGULAR","常规"),("BOUNDARY","奇异"),("WARNING","收敛警告")]):
    y = 368+81*i
    n = int(counts.loc[k].sum())
    good,edge = [int(counts.loc[k,t]) for t in ["REGULAR","BOUNDARY"]]
    assert good+edge==n
    d.line(62,y-38,705,y-38)
    d.text(62,y+7,label,21,INK,True)
    d.text(270,y+7,n,24,INK,True,"end",k+"-n",True)
    d.box(305,y-12,200*good/n,24,TEAL,k+"-goodbar")
    d.box(305+200*good/n,y-12,200*edge/n,24,BLUE,k+"-edgebar")
    for x,num,s,color in [(567,good,"good",TEAL),(705,edge,"edge",BLUE)]:
        d.text(x,y+7,num,23,color,True,"end",k+"-"+s,True)
d.line(62,578,705,578)
d.text(62,623,"主模型合计",21,INK,True)
for x,z,c in [(270,139,INK),(567,68,TEAL),(705,71,BLUE)]:
    d.text(x,623,z,27,c,True,"end",latin=True)
d.text(62,688,"色条按原状态分行，各行总长为 100%。",19,MUTED)
d.text(62,728,"71 个边界拟合均涉及样本项，其中 1 个还涉及",20,INK)
d.text(62,762,"细胞类型项。全部保留，并单列边界状态。",20,INK)
d.line(749,224,749,784)
for x,title in [(795,"拟合方案"),(1160,"常规"),(1260,"边界"),(1378,"警告")]:
    d.text(x,307,title,19,MUTED,anchor="start" if x==795 else "end")
designs = [("labels","default","旧编号 · 默认"),("labels","bobyqa","旧编号 · 复拟"),
           ("samples","default","样本 ID · 默认"),("samples","bobyqa","样本 ID · 主模型"),
           ("nested","bobyqa","器官内区分类型"),("no_flag","bobyqa","排除旗叶")]
for i,(key,method,label) in enumerate(designs):
    y = 366+52*i
    if key=="samples" and method=="bobyqa":
        d.box(782,y-33,607,46,PALE)
    r = models.loc[(key,method)]
    assert r.regular+r.boundary+r.warning==139 and r.constant==1
    d.text(795,y,label,20,INK,i==3)
    for x,t,c in [(1160,"regular",TEAL),(1260,"boundary",BLUE),(1378,"warning",RED)]:
        d.text(x,y,r[t],22,c,True,"end",f"fit-{i}-{t}",True)
for i,(field,label) in enumerate([("nested_zero","按器官区分类型"),("no_flag_zero","排除旗叶")]):
    diff = int((sens.sample_zero!=sens[field]).sum())
    d.text(795,702+i*47,label+"后，样本项边界判断改变",19,MUTED)
    d.text(1378,702+i*47,f"{diff} / 139",23,INK,True,"end",field,True)
d.note("原 7 个警告中，4 个在主模型中为常规，3 个处于边界。主模型中收敛警告数为 0。",
       "边界表示至少一个方差分量估计接近零，不能据此证明生物学差异为零。右上统计整体边界，右下只看样本项。")

out.mkdir(parents=True)
p.save(out,"C_pairs")
d.save(out,"D_variance")
print("PASS 60B",out,"56 pairs, 139 fits, 1 constant. 请查看相关范围和模型去向。")
