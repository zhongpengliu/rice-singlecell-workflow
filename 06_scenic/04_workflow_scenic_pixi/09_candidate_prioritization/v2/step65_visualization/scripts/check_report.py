"""复检汇编。参数为图件名、报告名。逐页对照独立 PDF、SVG、网页矩阵及第 63 步主检验。"""
from collections import Counter
import re
import subprocess
from xml.etree import ElementTree as ET
import numpy as np
from verify65 import RUN, P, R, ROOT, rows, args, labels, compact, pdf_pages, pixels

run,report = args(2)
out = ROOT/"report"/report
pdf = out/"candidates.pdf"
web = out/"candidates.html"
assert not any(path.is_symlink() for path in [out,out.parent,pdf,web])
text = pdf_pages(pdf,10)
html = web.read_text(encoding="utf-8")
assert html.startswith("<!doctype html>") and html.endswith("</html>\n")
assert not re.search(r'<iframe|<img|<image|<object|\bsrc=|url\(|\bfetch\(|XMLHttpRequest',html,re.I)
assert re.findall('<a href="#([^"]+)"',html)==[f"p{i}" for i in range(1,11)]+["matrix"]
assert re.findall('<section id="([^"]+)"',html)==[f"p{i}" for i in range(1,11)]
ids = re.findall(r' id="([^"]+)"',html)
assert len(set(ids))==len(ids) and html.count("<script>")==1 and "default-src 'none'" in html
graphics = re.findall("<svg .*?</svg>",html,re.S)
assert len(graphics)==10
stems = [("selection","A_selection"),("selection","B_grades"),("evidence","C_factors"),("evidence","D_paths"),
         ("networks","E_review"),("networks","F_first"),("contexts","G_types"),("contexts","H_samples")]
for i,svg in enumerate(graphics,1):
    root = ET.fromstring(svg)
    labels(root,text[i-1])
    assert f"{i:02d}/10" in compact(text[i-1])
    render = pixels(pdf,i)
    if 2<=i<=9:
        folder,name = stems[i-2]
        path = ROOT/folder/run/name
        assert svg.replace(f' id="p{i}-',' id="')==path.with_suffix(".svg").read_text(encoding="utf-8")
        assert compact(pdf_pages(path.with_suffix(".pdf"),1)[0])==compact(text[i-1])
        assert np.array_equal(render,pixels(path.with_suffix(".pdf"),1)), name

# 检查边界及同一基线上明显重叠的词块。
bbox = ET.fromstring(subprocess.check_output(["/usr/bin/pdftotext","-bbox",pdf,"-"]))
pages = bbox.findall(".//{*}page")
assert len(pages)==10
for i,page in enumerate(pages,1):
    words = [tuple(float(w.get(k)) for k in ("xMin","yMin","xMax","yMax")) for w in page.findall(".//{*}word")]
    assert len(words)>50 and all(25<x<a<818 and 9<y<b<588 for x,y,a,b in words),i
    for x,y,a,b in words:
        assert not any(x<X<a-.8 and abs(y+b-Y-B)<7 for X,Y,A,B in words), (i,x,y,a,b)

# 以 187 条明细独立重数封面与两条路径。
full = rows(R/"all_edges.tsv")
source = {(r["TF"],r["target"]):r for r in rows(R/"robust.tsv")}
select = [r for r in source.values() if r["path"]!="NONE"]
tf = Counter(x["TF"] for x in select)
first = sum(int(r["first_review"]) for r in select)
assert len(full)==19424 and len(source)==187 and len(select)==14 and first==11
cover = {z.get("id"):z for z in ET.fromstring(graphics[0]) if z.get("id")}
assert int(cover["p1-number"].text)==first
for j in range(3):
    gene = cover[f"p1-tf-{j}"].text
    assert tf[gene]==int(cover[f"p1-n-{j}"].text)
    grains = Counter(el.get("fill") for key,el in cover.items() if key.startswith(f"p1-grain-{j}-"))
    expected = Counter("#ffb27f" if r["first_review"]=="0" else "#7cdbba" if r["path"]=="PARAMETER"
                       else "#a8caff" for r in select if r["TF"]==gene)
    assert grains==expected
assert sum(r["motif_basis"]=="inferred" for r in source.values())==185
flow = rows(P.parent.parent/"08_sample_audit/coverage/rice/flow.tsv")
assert len(flow)==16 and sum(int(r["step26"]) for r in flow)==115395
assert sum(int(r["metacells"]) for r in flow)==3522
for s in ("19,424","115,395","3,522","187条","153条","41条","14条","11条"):
    assert s in compact(text[0]),s

# 网页补充矩阵的 784 个方格必须与 62、63 的分组结果一一对应。
def key(r):
    return r["organ"],r["cell_type"],r["target"]


lookup = {r["target"]:r for r in select}
q = rows(P/"step62_expression_support/review"/RUN/"robust_contexts.tsv")
z = rows(P/"step63_robustness/sensitivity"/RUN/"robust_contexts.tsv")
base = {key(r):r for r in q if r["cell_type"]!="ALL" and r["target"] in lookup}
grid = {key(r):r for r in z if r["target"] in lookup}
assert len(grid)==len(base)==784 and base.keys()==grid.keys()
table = ET.fromstring(re.search("<table .*?</table>",html,re.S).group())
targets = [n.find("span").text for n in table.find("thead/tr").findall("th")[1:]]
assert len(targets)==14 and set(targets)==set(lookup)
assert re.findall('<option value="([^"]+)">',html)==["all","first","hold"]+targets
assert [r.get("data-target") for r in ET.fromstring(graphics[5]).findall("{*}g")]==targets
seen = set()
stats = Counter()
symbols = {"full":"27","rss":"R","strict":"◆","base":"●","opp":"×","none":"·","na":"/"}
for tr in table.find("tbody").findall("tr"):
    organ,cell = tr.find("th").text.split(" / ")
    assert len(tr.findall("td"))==14
    for target,tag in zip(targets,tr.findall("td")):
        k = organ,cell,target
        a,b = base[k],grid[k]
        code = ("full" if b["settings_hit"]=="27" else
                "rss" if a["sensitivity"]=="1" and a["rss_organ"]==a["rss_type"]=="KEPT" else
                "strict" if a["sensitivity"]=="1" else "base" if a["localized"]=="1" else
                "opp" if b["strong_opposite"]=="1" else "none" if a["localized"]=="0" else "na")
        assert a["TF"]==b["TF"]==lookup[target]["TF"]
        assert tag.get("class")==code and tag.text==symbols[code] and tag.get("data-target")==target
        assert tag.get("data-first")==lookup[target]["first_review"] and k not in seen
        seen.add(k)
        stats[code] += 1
assert len(seen)==784 and stats["full"]==8 and stats["rss"]==7 and stats["strict"]==6 and stats["opp"]==2

# 末页的点估计、横线两端和双侧 P 值分别与 63C、63D 原表比对。
last = {z.get("id"):z for z in ET.fromstring(graphics[-1]) if z.get("id")}
tests = rows(P/"step63_robustness/permutation"/RUN/"tests.tsv")
rates = rows(P/"step63_robustness/comparison"/RUN/"contrasts.tsv")
assert len(tests)==16 and all(float(v["p_holm"])==1 for v in tests)
for i,method in enumerate(("edge","TF")):
    def main(data):
        return next(x for x in data if x["design"]=="MAIN10" and x["setting"]=="M10_R30_D10"
                    and x["weighting"]==method)
    row,obs = main(tests),main(rates)
    for j,k in enumerate(["focus_pct","ref_pct"]):
        assert last[f"p10-pct-{i}-{j}"].text==f"{float(obs[k]):.2f}%"
    assert last[f"p10-delta-{i}"].text==f"{float(obs['diff_pp']):+.2f}"
    assert last[f"p10-p-{i}"].text==f"{float(row['p_two_sided']):.5f}"
    for item,field,name in [("dot","cx","diff_pp"),("range","x1","null_lo_pp"),("range","x2","null_hi_pp")]:
        assert abs(float(last[f"p10-{item}-{i}"].get(field))-873-25*float(row[name]))<1e-6
print("PASS 65E 10 pages, 8 identical plots, 11 links, 784 cells, fonts, word bounds and matched tests")
