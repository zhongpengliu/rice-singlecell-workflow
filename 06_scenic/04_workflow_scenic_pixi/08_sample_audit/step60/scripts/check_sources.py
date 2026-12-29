"""复检 A、B。按作者样本表和第 59 步的分类计数独立还原分母。"""
from inspect_figures import ROOT, names, rows, Figure

folder = ROOT/"sources"/names()[0]
a = Figure(folder,"A_samples",2)
b = Figure(folder,"B_libraries",3)
samples = rows("sources/rice/samples.tsv")
author = {x["sample"]:int(x["author_cells"]) for x in rows("author/rice/samples.tsv")}
comp = rows("step59/composition/rice/composition.tsv")
assert len(samples)==len(author)==16 and len(comp)==112
assert sum(author.values())==115395 and sum(int(x["n_mc"]) for x in comp)==3522
assert sum(int(x["paper_singlets"]) for x in samples)==116564
for x in samples:
    key = x["sample"]
    n = sum(int(r["n_cells"]) for r in comp if r["sample"]==key)
    assert n==author[key]==int(x["author_cells"])
    a.coord(x["organ"]+"-"+x["replicate"],"width",n*196/32000)
    a.text(x["organ"]+"-"+x["replicate"]+"-n",f"{n:,}")
    total = int(x["paper_singlets"])
    if x["organ"]=="Flag_Leaf":
        i = int(x["replicate"][-1])-1
        a.text(f"leaf-{i}",f"{n:,} / {total:,}")
        a.coord(f"gap-{i}","width",490*(total-n)/total)
        a.text(f"loss-{i}",f"相差 {total-n:,} 个，占 {(total-n)/total:.2%}")
    else:
        assert total==n
for k in {x["organ"] for x in samples}:
    group = [r for r in comp if r["organ"]==k]
    a.text(k+"-cells",format(sum(int(r["n_cells"]) for r in group),","))
    a.text(k+"-mc",sum(int(r["n_mc"]) for r in group))

# 交换对照按文库名重分，不使用 assigned 或 comparison 标记。
cross = rows("flag_leaf/rice/cross_match.tsv")+rows("step59/origins/rice/cross.tsv")
assert len(cross)==16
for k in ["Root","Flag_Leaf","Tiller_Bud","Spikelet"]:
    part = [x for x in cross if x["matrix_sample"].startswith(k+"_")]
    n = sum(z for key,z in author.items() if key.startswith(k+"_"))
    hit = same = exact = 0
    assert len(part)==4
    for r in part:
        num = int(r.get("exact_umi_genes",r.get("exact_UMI_and_genes")))
        if r.get("sample",r.get("author_sample"))==r["matrix_sample"]:
            exact += num
        else:
            same += num
            hit += int(r.get("raw_hits",r.get("raw_matched")))
    assert exact==n and same==0
    for label,z in [("all",n),("ok",exact),("raw",hit),("swap",same)]:
        b.text(k+"-"+label,f"{z:,}")
    b.coord(k+"-hit","width",318*hit/n)
    if k in ["Tiller_Bud","Spikelet"]:
        group = [x for x in comp if x["organ"]==k]
        types = set(x["cell_type"] for x in group)
        for t in types:
            total = sum(int(x["n_cells"]) for x in group if x["cell_type"]==t)
            observed = sum(int(x["n_cells"]) for x in group if x["cell_type"]==t and x["replicate"]=="Rep1")
            assert observed==round(total*author[k+"_Rep1"]/n)
        b.text(k+"-matches",f"{len(types)} / {len(types)}")
        assert b.items[k+"-suffix"].text.endswith("-1" if k=="Tiller_Bud" else "-10")
flag = rows("flag_leaf/rice/cross_match.tsv")
assert sum(int(x["filtered_matched"]) for x in flag if x["author_sample"]==x["matrix_sample"])==4394-11
print("PASS 60A independent 16 samples, 112 groups, 16 ARC comparisons")
