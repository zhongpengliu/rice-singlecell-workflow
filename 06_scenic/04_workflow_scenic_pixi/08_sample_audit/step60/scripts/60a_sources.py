"""60A  样本来源、旗叶差额和文库交叉核对。完成后看 sources/运行名/A 和 B。"""
from panel import Page, table, output, ORGANS, TEAL, BLUE, RED, INK, MUTED, LIGHT, PEACH, PALE

out = output("sources")
flow = table("coverage/rice/flow.tsv")
libs = table("sources/rice/libraries.tsv").query("scope == 'atlas'")
flag = table("flag_leaf/rice/trace.tsv").sort_values("replicate")
flag_check = table("flag_leaf/rice/cross_match.tsv")
origin = table("step59/origins/rice/origin.tsv").set_index("organ")
check = table("step59/origins/rice/cross.tsv")

# 只画主图谱。RNA 和 ATAC 是同一样本的两套文库。
assert len(flow) == flow["sample"].nunique() == 16 and set(libs["sample"]) == set(flow["sample"])
assert libs.groupby(["sample","assay"]).size().tolist() == [1] * 32
assert (flow[["author_cells","retained","step25","step26"]].nunique(axis=1) == 1).all()
assert (flow.paper_singlets - flow.step26).equals(flow.paper_minus_author)
assert set(flow.loc[flow.paper_minus_author > 0, "organ"]) == {"Flag_Leaf"}
assert (flow.paper_singlets.sum(),flow.step26.sum(),flow.metacells.sum()) == (116564,115395,3522)
assert flag.paper_minus_author.tolist() == [1119,50] and flag.raw_only.sum() == 11

p = Page(2, "图 A     /     第 57 步", "旗叶的 1,169 个细胞差额在作者对象中已可见",
         "论文记录 116,564 个细胞。作者对象中的 115,395 个细胞全部进入第 25、26 步，最终形成 3,522 个 metacell。")
p.text(62,244,"八个器官的实际细胞数",26,INK,True)
for x, color, label in [(528,TEAL,"Rep1"),(667,BLUE,"Rep2")]:
    p.box(x,227,20,16,color)
    p.text(x+30,243,label,20,MUTED,latin=True)
for x, label in [(62,"器官"),(193,"样本细胞数"),(487,"Rep1"),(579,"Rep2"),(687,"合计"),(803,"metacell")]:
    p.text(x,297,label,19,MUTED,anchor="start" if x<400 else "end")
for j,(organ,label) in enumerate(ORGANS.items()):
    g = flow[flow.organ == organ].sort_values("replicate")
    assert list(g.replicate) == ["Rep1","Rep2"]
    y = 344+54*j
    if organ == "Flag_Leaf":
        p.box(56,y-31,762,46,PEACH)
    p.text(62,y,label,21,RED if organ=="Flag_Leaf" else INK,True)
    x = 193
    for rep,n,color,end in zip(g.replicate,g.step26,[TEAL,BLUE],[487,579]):
        width = n * 196 / 32000
        p.text(end,y,f"{n:,}",21,color,True,"end",f"{organ}-{rep}-n",True)
        p.box(x,y-18,width,19,color,f"{organ}-{rep}")
        x += width
    p.text(687,y,f"{g.step26.sum():,}",22,INK,True,"end",organ+"-cells",True)
    p.text(803,y,g.metacells.sum(),21,MUTED,False,"end",organ+"-mc",True)
p.text(62,777,"SP 是幼穗 SP8，项目中的 Spikelet 对应种子。",19,MUTED)
p.line(847,222,847,786)
p.text(888,244,"旗叶的差额集中在 Rep1",26,INK,True)
p.text(888,294,"作者对象细胞数 / 论文 Singlet 数",19,MUTED)
for j,r in enumerate(flag.itertuples()):
    y = 349 + j*129
    p.text(888,y,r.replicate,22,INK,True,latin=True)
    p.text(1378,y,f"{r.author_cells:,} / {r.paper_singlets:,}",25,INK,True,"end",f"leaf-{j}",True)
    a = 490*r.author_cells/r.paper_singlets
    p.box(888,y+17,a,21,TEAL)
    p.box(888+a,y+17,490-a,21,RED,f"gap-{j}")
    p.text(1378,y+70,f"相差 {r.paper_minus_author:,} 个，占 {r.paper_minus_author/r.paper_singlets:.2%}",
           20,RED,True,"end",f"loss-{j}")
p.line(888,584,1378,584)
p.text(888,633,"4,394",42,TEAL,True,latin=True)
p.text(1026,631,"个旗叶细胞均命中 ARC raw",20,INK)
p.text(888,687,"仅使用 filtered 时会少 11 个已知细胞。",20,MUTED)
p.text(888,726,"无法据此解释 1,169 个细胞的差额。",20,MUTED)
p.note("主图谱按 16 份样本统计。每份样本有 RNA 和 ATAC 两套文库，表达分析使用 RNA。",
       "另外 6 份发育时期样本未并入主图谱。尚无差额对应的条码与处理记录，不能确定差额的具体成因。")

# 旗叶核查来自第 57 步，另外三个器官取自第 59 步。短条码命中和计数吻合分开画。
b = Page(3, "图 B     /     第 57、59 步", "交换文库后，短条码仍可能命中",
         "同一器官内交换 Rep1 与 Rep2 的 ARC 矩阵。逐细胞同时核对 RNA UMI 和检出基因数，原配对与交换配对可以区分。")
b.text(62,245,"四个器官的文库对照",26,INK,True)
b.text(1378,244,"两份样本合计    /    单位为细胞",19,MUTED,anchor="end")
for x,label in [(62,"器官"),(337,"细胞总数"),(596,"原配对计数均吻合"),(687,"交换后 raw 短条码命中率"),(1144,"命中数"),(1378,"交换后计数均吻合")]:
    b.text(x,303,label,19,MUTED,anchor="start" if x in (62,687) else "end")
for j,k in enumerate(["Root","Flag_Leaf","Tiller_Bud","Spikelet"]):
    if k=="Flag_Leaf":
        original = flag_check[flag_check.comparison=="assigned"]
        swapped = flag_check[flag_check.comparison=="swapped"]
        exact = original.exact_UMI_and_genes.sum()
        hit = swapped.raw_matched.sum()
        same = swapped.exact_UMI_and_genes.sum()
    else:
        records = check[check["sample"].str.startswith(k+"_")]
        original = records[records.assigned]
        swapped = records[~records.assigned]
        exact = original.exact_umi_genes.sum()
        hit = swapped.raw_hits.sum()
        same = swapped.exact_umi_genes.sum()
    n = flow.loc[flow.organ==k,"step26"].sum()
    assert len(original)==len(swapped)==2 and exact==n and same==0 and 0<=hit<=n
    y = 359+55*j
    b.line(62,y-37,1378,y-37)
    b.text(62,y,ORGANS[k],22,INK,True)
    for x,num,key,color in [(337,n,"all",INK),(596,exact,"ok",TEAL),(1144,hit,"raw",RED),(1378,same,"swap",INK)]:
        b.text(x,y,f"{num:,}",23,color,True,"end",k+"-"+key,True)
    b.box(687,y-17,318,16,LIGHT)
    b.box(687,y-17,318*hit/n,16,RED,k+"-hit")

b.line(62,558,1378,558)
b.text(62,612,"两组需要补充来源记录的样本",25,INK,True)
for j,k in enumerate(["Tiller_Bud","Spikelet"]):
    r = origin.loc[k]
    assert r.suffix1==r.suffix2 and r.rounded_matches==r.types
    x = 62 + 670*j
    b.box(x,639,645,95,PALE)
    b.text(x+21,698,f"{int(r.types)} / {int(r.types)}",37,TEAL,True,key=k+"-matches",latin=True)
    b.text(x+148,678,f"{ORGANS[k]}两份样本共用后缀 -{int(r.suffix1)}",21,INK,True,key=k+"-suffix")
    b.text(x+148,712,"所有类型计数都符合总体比例取整值",19,MUTED)
b.text(62,779,"取整核查将每种类型的总细胞数乘以该器官 Rep1 的比例，再四舍五入，逐一对照作者注释中的 Rep1 数量。",20,MUTED)
b.note("第 25 步使用同一批 ARC raw，原配对吻合主要核实了数据流转。判断归属还需结合交换文库的结果。",
       "共享后缀和取整吻合不能证明人为拆分，也不能确定是否来自独立植株。保留原标签，另做六器官对照。")

out.mkdir(parents=True)
p.save(out,"A_samples")
b.save(out,"B_libraries")
print("PASS 60A",out,"16 samples, 4 organ contrasts. 请检查旗叶差额和交换命中数。")
