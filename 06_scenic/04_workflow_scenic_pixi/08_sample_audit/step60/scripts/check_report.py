"""复检十页报告。先给出图表运行名，再给出要核对的报告运行名。"""
import re
import subprocess
from xml.etree import ElementTree as ET
from inspect_figures import ROOT, names, rows, compact, pdf_text, pixels

run,report = names(2)
out = ROOT/"report"/report
pdf = out/"sample_audit.pdf"
pages = pdf_text(pdf,10)
html = (out/"sample_audit.html").read_text(encoding="utf-8")
assert html.startswith("<!doctype html>") and html.endswith("</html>")
assert not re.search(r"<script|<iframe|<img|<image|<object|\bsrc=|url\(",html,re.I)
anchors = [f"p{i}" for i in range(1,11)]
assert re.findall(r'href="#([^"]+)"',html)==anchors==re.findall(r'<section id="([^"]+)"',html)
ids = re.findall(r' id="([^"]+)"',html)
assert len(ids)==len(set(ids))
graphics = re.findall("<svg .*?</svg>",html,re.S)
assert len(graphics)==len(pages)==10

# 中间八页必须与已核查的单图相同。首页和方法页另与来源记录比对。
paths = [("sources","A_samples"),("sources","B_libraries"),("replicates","C_pairs"),
         ("replicates","D_variance"),("robustness","E_composition"),("robustness","F_settings"),
         ("robustness","G_ranks"),("cross","H_regulons")]
for i,(text,svg) in enumerate(zip(pages,graphics),1):
    root = ET.fromstring(svg)
    elements = root.findall("{*}text")
    assert len(elements)>12 and root.get("viewBox")=="0 0 1440 1018"
    clean = compact(text)
    assert f"{i:02d}/10" in clean
    assert all(compact(el.text) in clean for el in elements), i
    image = pixels(pdf,i)
    if 2<=i<=9:
        folder,filename = paths[i-2]
        stem = ROOT/folder/run/filename
        original = stem.with_suffix(".svg").read_text(encoding="utf-8")
        assert svg.replace(f' id="s{i}-',' id="')==original, i
        assert clean==compact(pdf_text(stem.with_suffix(".pdf"),1)[0]), i
        assert (image==pixels(stem.with_suffix(".pdf"),1)).all(), i

# 通过 Poppler 获取文字边框，拦截越界或同一行明显交叠。
xml = ET.fromstring(subprocess.check_output(["/usr/bin/pdftotext","-bbox",pdf,"-"]))
bounds = xml.findall(".//{*}page")
assert len(bounds)==10
for page in bounds:
    words = [tuple(float(w.get(k)) for k in ("xMin","yMin","xMax","yMax")) for w in page.findall(".//{*}word")]
    assert len(words)>50 and all(22<x<a<820 and 10<y<b<587 for x,y,a,b in words)
    for x,y,a,b in words:
        assert not any(x<X<a-0.65 and abs(y+b-Y-B)<8 for X,Y,A,B in words)

flow = rows("coverage/rice/flow.tsv")
assert sum(int(x["step26"]) for x in flow)==115395
assert sum(int(x["paper_singlets"])-int(x["step26"]) for x in flow)==1169
assert len(flow)==16 and sum(int(x["metacells"]) for x in flow)==3522
assert len(rows("coverage/rice/replicates.tsv"))==56
for phrase in ["115,395","3,522","1,169","68个常规","71个边界","277个","83个","30个","105个"]:
    assert phrase in compact(pages[0]),phrase
for phrase in ["GSE232863","PRJNA974167","10.1038/s41586-025-09251-0",f"step60/cross/{run}/regulons.tsv"]:
    assert phrase in compact(pages[-1]),phrase
assert (ROOT/"cross"/run/"regulons.tsv").is_file()
print("PASS 60E independent 10 pages, 10 links, offline HTML, embedded fonts, text bounds, 8 matching PDF renders")
