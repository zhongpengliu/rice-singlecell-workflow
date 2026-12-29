"""复检共用的读取与图形核对。无需导入绘图脚本，不改任何结果。"""
import csv
import re
from io import BytesIO
import subprocess
import sys
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np
from PIL import Image

BASE = Path("08_sample_audit")
ROOT = BASE / "step60"


def names(count=1):
    a = sys.argv[1:]
    if len(a)!=count or any(not re.fullmatch("[A-Za-z0-9_-]+",s) for s in a):
        sys.exit(f"需要 {count} 个运行名")
    return a


def rows(path):
    with (BASE/path).open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def compact(s):
    return "".join(s.split())


def pdf_text(pdf, pages):
    meta = subprocess.check_output(["/usr/bin/pdfinfo",pdf], text=True)
    assert re.search(r"Pages:\s+"+str(pages)+r"\b",meta), pdf
    assert re.search(r"Page size:\s+842 x 595 pts",meta), pdf
    fonts = subprocess.check_output(["/usr/bin/pdffonts",pdf],text=True).splitlines()[2:]
    assert fonts and all(line.split()[-5]=="yes" for line in fonts), pdf
    text = subprocess.check_output(["/usr/bin/pdftotext","-raw",pdf,"-"],text=True)
    assert "\ufffd" not in text and "□" not in text
    items = [s for s in text.split("\f") if s.strip()]
    assert len(items)==pages, pdf
    return items


def pixels(pdf, page):
    # Poppler 逐页渲染到内存，再读 RGB。用于发现只换图片、空白页或明显错版。
    raw = subprocess.check_output(["/usr/bin/pdftoppm","-f",str(page),"-l",str(page),
                                   "-singlefile","-scale-to-x","720","-scale-to-y","509",pdf])
    # 不同版本的 Poppler 在换算 A4 尺寸时可能进位 1 个像素。
    image = Image.open(BytesIO(raw)).convert("RGB")
    assert abs(image.width-720)<=1 and abs(image.height-509)<=1, image.size
    a = np.asarray(image.resize((720,509)))
    assert (a.min(axis=2)<180).mean()>0.015
    return a


class Figure:
    def __init__(self, folder, name, page):
        svg,pdf,png = [folder/(name+"."+ext) for ext in ["svg","pdf","png"]]
        root = ET.parse(svg).getroot()
        assert root.get("viewBox")=="0 0 1440 1018"
        tags = [e for e in root if e.get("id")]
        self.items = {e.get("id"):e for e in tags}
        assert len(tags)==len(self.items)
        self.text("page",f"{page:02d}   /   10")
        text = compact(pdf_text(pdf,1)[0])
        for el in root.findall("{*}text"):
            assert compact(el.text) in text, (name,el.text)
        with Image.open(png) as source:
            assert source.format=="PNG" and source.size==(3600,2545)
            image = np.asarray(source.convert("RGB").resize((720,509)))
        self.render = pixels(pdf,1)
        error = abs(self.render.astype(float)-image).mean()
        assert error<9,(name,error)
        print(name,"SVG labels and PDF/PNG checked, mean RGB difference",round(error,3))

    def text(self, key, value):
        assert self.items[key].text==str(value), (key,self.items[key].text,value)

    def coord(self, key, field, value):
        assert abs(float(self.items[key].get(field))-value)<1e-6,(key,field,value)
