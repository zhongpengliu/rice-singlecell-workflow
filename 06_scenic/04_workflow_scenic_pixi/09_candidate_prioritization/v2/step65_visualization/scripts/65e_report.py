"""65E。只汇编已有的 8 张图，生成 10 页矢量 PDF 和离线交互 HTML。
参数一为图件运行名，参数二为报告运行名。查看 report/报告运行名/candidates.*。
"""
from collections import Counter
import re
from html import escape
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from xml.etree import ElementTree as ET
from graphics65 import Page, ROOT, E, G, add, read, review, output, require, TEAL, BLUE, RUST, INK, SUB, RULE, MINT, EN, MONO

out = output("report",2)
run = sys.argv[1]
inputs = [("selection","A_selection"),("selection","B_grades"),("evidence","C_factors"),("evidence","D_paths"),
          ("networks","E_review"),("networks","F_first"),("contexts","G_types"),("contexts","H_samples")]
figures = [ROOT/part/run/name for part,name in inputs]
for path in figures:
    for ext in (".svg",".pdf",".png"):
        f = path.with_suffix(ext)
        require(f.is_file() and not f.is_symlink() and not f.parent.is_symlink(),f)
edges = review()
require(all(re.fullmatch(r"LOC_Os[0-9]{2}g[0-9]{5}",x[field]) for x in edges for field in ("TF","target"))
        and all(x["first_review"] in ("0","1") for x in edges), "网页中的 MSU7 编号与标记")
focus = read(G/"robust.tsv")
tests = [r for r in read(E/"cohort_tests.tsv") if r["design"]=="MAIN10" and r["setting"]=="M10_R30_D10"]
require(len(tests)==2 and len(focus)==187 and sum(int(r["strict_groups"])>0 for r in focus)==41,
        "报告的集合和主对照")
require(Counter(r["motif_basis"] for r in focus)=={"inferred":185,"inferred_and_transfer":2},
        "代表位点的注释来源")
first = [r for r in edges if r["first_review"]=="1"]
# 同时用重点表和分 TF 表核对本批标签，避免把真实基因编号写死在源码中。
counts = Counter(r["TF"] for r in first)
by_tf = {r["TF"]:int(r["first_review"]) for r in read(G/"by_tf.tsv") if int(r["first_review"])}
require(sorted(counts.values())==[1,10] and counts==by_tf
        and {(r["TF"],r["target"]) for r in first}
        == {(r["TF"],r["target"]) for r in focus if r["first_review"]=="1"}, "优先查阅的关系与 TF 分布")
leader = counts.most_common(1)[0][0]

# 封面。每粒代表一条查阅关系，颜色指示进入路径或待核状态。
p = Page(1,"综合报告     /     第 61 至 65 步","日本晴水稻单细胞候选调控网络",
         "从 19,424 条 TF 与靶基因关系出发，逐层核对体外结合、细胞类型表达与 Regulon 特异性。")
p.box(72,245,1456,331,INK,radius=12)
p.txt(114,320,"本轮优先查阅",24,"#bce6d9",True)
p.txt(109,449,len(first),130,"#ffffff",True,key="number",font=EN)
p.txt(283,440,"条候选关系",38,"#ffffff",True)
p.txt(117,526,"14 条进入查阅清单，3 条仍需补查背景。",22,"#dcecea")
p.line(654,286,654,535,"#477078",1.5)
p.txt(708,305,"每粒对应一条关系",19,"#deeeed")
for i,(txt,color) in enumerate([("参数稳定","#7cdbba"),("双榜保留","#a8caff"),("待核","#ffb27f")]):
    p.dot(1072+149*i,298,7,color)
    p.txt(1089+149*i,305,txt,18,"#ffffff")
for i,tf in enumerate(dict.fromkeys(q["TF"] for q in edges)):
    y = 366+i*74
    group = [q for q in edges if q["TF"]==tf]
    p.txt(708,y+7,tf,23,"#ffffff",True,key=f"tf-{i}",font=MONO)
    for j,x in enumerate(group):
        color = "#ffb27f" if x["first_review"]=="0" else "#7cdbba" if x["path"]=="PARAMETER" else "#a8caff"
        cx = 989+43*j
        add(p.root,"ellipse",f"grain-{i}-{j}",cx=cx,cy=y,rx=10,ry=19,fill=color,
            transform=f"rotate(38 {cx} {y})")
    p.txt(1472,y+9,len(group),29,"white",True,"end",f"n-{i}",EN)
sections = [("02 / 03","筛选和分级","187 条在 96 项结合设置中均命中。表达核查得到 153 条基础支持，41 条达加严条件。"),
            ("04 / 05","证据分布","8 条在 27 项表达设置中均命中，另有 6 条在加严命中组同时获得两套 RSS 支持。"),
            ("06 / 07","候选网络",f"11 条优先关系中有 10 条来自 {leader}。请同时留意单个 TF 的集中影响。"),
            ("08 / 09","细胞类型","对照组别矩阵、两份样本的相关系数、共同检出数以及相对其他类型的检出率差。"),
            ("10","总体检验","按关系和按 TF 等权时差异方向不同。整体置换检验未显示明确的表达支持富集。")]
for i,(pages,title,detail) in enumerate(sections):
    y = 637+i*63
    p.txt(82,y,pages,21,TEAL,True,font=EN)
    p.txt(242,y,title,23,INK,True)
    p.txt(457,y,detail,20,SUB)
    p.line(72,y+24,1528,y+24)
p.note("优先查阅是本次研究的复核顺序。箭头展示候选方向，不能据此判定体内因果作用或激活、抑制。",
       "日本晴   /   MSU7     ·     115,395 个细胞汇成 3,522 个 metacell     ·     8 个器官，16 份样本     ·     每个器官 2 份样本")
cover = p

# 末页。横线是零分布的分位数，不是观测效应的置信区间。
p = Page(10,"判读     /     匹配与局限","主匹配结果未显示明确的整体表达富集",
         "同一 TF 内匹配靶基因的平均表达量、检出率和可比组数。主设计保留 156 条重点关系和 916 条参考关系。")
for x,caption in [(161,"加严判据"),(344,"重点率"),(479,"参考率"),(873,"差值与置换范围（百分点）"),
                  (1236,"差值"),(1428,"双侧 P 值")]:
    p.txt(x,269,caption,20,SUB,True,"middle")
for tick in [-10,-5,0,5,10]:
    x = 873+25*tick
    p.txt(x,315,tick,18,SUB,False,"middle",font=EN)
    p.line(x,328,x,478,SUB if tick==0 else RULE,2 if tick==0 else 1.3)
for i,(name,label,color) in enumerate([("edge","按关系等权",TEAL),("TF","按 TF 等权",BLUE)]):
    r = next(t for t in tests if t["weighting"]==name)
    require(r["n_focus"]=="156" and r["n_ref"]=="916" and float(r["p_holm"])==1, "主检验")
    y = 360+i*87
    p.txt(85,y+8,label,24,INK,True)
    for j,k in enumerate(["focus_pct","ref_pct"]):
        p.txt(344+135*j,y+9,f"{float(r[k]):.2f}%",25,INK,False,"middle",f"pct-{i}-{j}",EN)
    lo,hi,delta = [float(r[k]) for k in ["null_lo_pp","null_hi_pp","diff_pp"]]
    p.line(873+25*lo,y,873+25*hi,y,color,4,f"range-{i}")
    for v in (lo,hi):
        p.line(873+25*v,y-10,873+25*v,y+10,color,3)
    p.dot(873+25*delta,y,11,color,f"dot-{i}","white",2)
    p.txt(1236,y+10,f"{delta:+.2f}",28,color,True,"middle",f"delta-{i}",EN)
    p.txt(1428,y+9,f"{float(r['p_two_sided']):.5f}",25,INK,False,"middle",f"p-{i}",EN)
p.txt(79,515,"圆点为重点率减参考率，横线为 19,999 次置换的中间 95% 范围。16 项 Holm 校正值均为 1。",21,SUB)
p.line(72,545,1528,545)
notes = [("结合与注释","187 条代表位点的 TF 与 motif 配对均为 C 级，185 条为推断，2 条兼含转移。DAP-seq 峰不能把矩阵来源改为直接测定。"),
         ("表达与类型","两份样本各有至少 3 个共同检出的 metacell。基础判据还要求正相关，并在同一样本内高于其他类型的表达与检出水平。"),
         ("加严与稳定","加严时每份至少 10 个 metacell，两种相关均 ≥ 0.30，检出率差 ≥ 10 个百分点。最严组合分别为 20、0.40、15。"),
         ("解读边界","网络推断和表达核查复用同一批图谱。每器官仅两份样本，metacell 和参数组合不能增加独立生物学重复数。")]
for j,(key,detail) in enumerate(notes):
    y = 604+89*j
    p.txt(77,y,key,23,TEAL,True)
    p.txt(278,y,detail,20,INK)
    p.line(73,y+34,1527,y+34)
p.note("回查时同时指定 TF、靶基因、器官和原始细胞类型。总体 P 值不能作为某条调控关系的显著性。",
       "项目来源    07_validation 第 50 步   ·   08_sample_audit 第 57 至 60 步   ·   09_candidate_prioritization 第 61 至 64 步")
back = p

# HTML 附加矩阵只保留展示分类。不会把上游表、脚本或文件路径打包进网页。
def matrix():
    chosen = {(r["TF"],r["target"]) for r in edges}
    data = {}
    for r in read(E/"robust_contexts.tsv"):
        pair = r["TF"],r["target"]
        if pair not in chosen:
            continue
        key = (r["organ"],r["cell_type"],pair)
        require(key not in data, "全组别矩阵主键")
        tag = "na" if r["base"]=="NA" else "none"
        if r["strong_opposite"]=="1":
            tag = "opp"
        if r["base"]=="1":
            tag = "base"
        if r["strict"]=="1":
            tag = "rss" if r["rss_type"]==r["rss_organ"]=="KEPT" else "strict"
        if r["settings_hit"]=="27":
            tag = "full"
        data[key] = tag
    require(len(data)==784,"14 × 56 个组合")
    symbol = {"na":"/","none":"·","opp":"×","base":"●","strict":"◆","rss":"R","full":"27"}
    meanings = dict(zip(symbol,["不可比","可比未命中","强反向","仅基础","其他加严","加严且双榜","27 项全中"]))
    cols = "".join(f'<th scope="col" data-target="{r["target"]}" data-first="{r["first_review"]}"><span>'
                   f'{r["target"]}</span></th>' for r in edges)
    text = '<thead><tr><th>器官 / 原始类型</th>'+cols+'</tr></thead><tbody>'
    for organ,kind in sorted({(a,b) for a,b,k in data}):
        text += f'<tr><th scope="row">{escape(organ)} / {escape(kind)}</th>'
        for r in edges:
            name = r["target"]
            code = data[organ,kind,(r["TF"],name)]
            text += (f'<td class="{code}" data-target="{name}" data-first="{r["first_review"]}" '
                     f'title="{name} · {meanings[code]}">{symbol[code]}</td>')
        text += "</tr>"
    return text+"</tbody>"


def page_html(i, stem):
    s = stem.with_suffix(".svg").read_text(encoding="utf-8")
    t = {el.get("id"):el.text for el in ET.fromstring(s) if el.get("id")}
    require(t["page"].split()[0]==f"{i:02d}",stem)
    s = s.replace(' id="',f' id="p{i}-')
    intro = "".join("<p>"+escape(t[k])+"</p>" for k in ["subtitle","finding","limit"])
    return (f'<section id="p{i}" aria-label="{labels[i-1]}"><div class="mobile">'
            f'<h2>{escape(t["headline"])}</h2>{intro}</div><div class="graphic" tabindex="0">{s}</div></section>')


# 同一套矢量图构成 PDF 和网页。汇编与绘图作业分开，缺图时停止。
out.mkdir(parents=True)
labels = ["概览","筛选","分级","TF 分布","路径","14 条","11 条","类型","双样本","判读"]
with TemporaryDirectory() as tmp:
    cover.save(Path(tmp),"cover",False)
    back.save(Path(tmp),"back",False)
    pages = [Path(tmp)/"cover",*figures,Path(tmp)/"back"]
    subprocess.run(["/usr/bin/pdfunite",*[s.with_suffix(".pdf") for s in pages],out/"candidates.pdf"],check=True)
    web = Path(__file__).with_name("report65.html").read_text(encoding="utf-8")
    links = "".join(f'<a href="#p{i}">{i:02d} {name}</a>' for i,name in enumerate(labels,1))
    options = "".join(f'<option value="{r["target"]}">{r["target"]}</option>' for r in edges)
    body = "".join(page_html(i,s) for i,s in enumerate(pages,1))
    web = web.replace("@LINKS@",links).replace("@OPTIONS@",options).replace("@PAGES@",body).replace("@MAP@",matrix())
    with (out/"candidates.html").open("x",encoding="utf-8") as f:
        f.write(web)
print("DONE 65E",out,"10 pages, 14 × 56 offline matrix")
