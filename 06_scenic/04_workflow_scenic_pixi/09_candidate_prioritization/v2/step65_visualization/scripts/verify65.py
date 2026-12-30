"""第 65 步独立读取与图像检查。只读文件，不导入作图代码。"""
import csv
import re
import subprocess
import sys
from io import BytesIO
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np
from PIL import Image

P = Path("09_candidate_prioritization/v2")
RUN = sys.argv[1] if len(sys.argv)>1 else ""  # 图件与第 61–64 步使用同一运行名。
ROOT = P/"step65_visualization"
R = P/"step64_integration/graded"/RUN
E = P/"step64_integration/evidence"/RUN


def args(n=1):
    a = sys.argv[1:]
    if len(a) != n or not all(re.fullmatch("[A-Za-z0-9][A-Za-z0-9_-]*", s) for s in a):
        sys.exit(f"需要 {n} 个有效运行名")
    if not __debug__:
        sys.exit("复检需要启用断言，请去掉 -O。")
    return a if n > 1 else a[0]


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def compact(s):
    return "".join(s.split())


def pdf_pages(pdf, n):
    info = subprocess.check_output(["/usr/bin/pdfinfo",pdf],text=True)
    assert re.search(r"Pages:\s+"+str(n)+r"\b",info) and re.search(r"Page size:\s+842 x 595 pts",info), pdf
    fonts = subprocess.check_output(["/usr/bin/pdffonts",pdf],text=True).splitlines()[2:]
    assert fonts and all(line.split()[-5]=="yes" for line in fonts), pdf
    text = subprocess.check_output(["/usr/bin/pdftotext","-raw",pdf,"-"],text=True)
    pages = [s for s in text.split("\f") if s.strip()]
    assert len(pages)==n and "\ufffd" not in text and "□" not in text, pdf
    return pages


def pixels(pdf, page):
    buf = subprocess.check_output(["/usr/bin/pdftoppm","-singlefile","-f",str(page),"-l",str(page),
                                   "-scale-to-x","960","-scale-to-y","679",pdf])
    im = Image.open(BytesIO(buf)).convert("RGB")
    assert abs(im.width-960)<=1 and abs(im.height-679)<=1
    pix = np.array(im.resize((960,679)),dtype=np.int16)
    assert (pix.min(axis=2)<182).mean()>.012, (pdf,page)
    return pix


def labels(root, text):
    words = compact(text)
    parts = root.findall(".//{*}text")
    assert len(parts)>12 and root.get("viewBox")=="0 0 1600 1131"
    for node in parts:
        assert compact(node.text) in words, (node.get("id"),node.text)


class Figure:
    def __init__(self, dest, stem, page):
        svg,pdf,png = [dest/(stem+"."+s) for s in ("svg","pdf","png")]
        assert not any(p.is_symlink() for p in [dest,dest.parent,svg,pdf,png])
        self.root = ET.parse(svg).getroot()
        tags = [z for z in self.root.iter() if z.get("id")]
        self.items = {z.get("id"):z for z in tags}
        assert len(tags)==len(self.items)
        self.text("page",f"{page:02d}    /    10")
        labels(self.root,pdf_pages(pdf,1)[0])
        with Image.open(png) as image:
            assert image.size==(3600,2545) and image.format=="PNG"
            png_rgb = np.array(image.convert("RGB").resize((960,679)),dtype=np.int16)
        diff = np.abs(png_rgb-pixels(pdf,1)).mean()
        assert diff<9, (stem,diff)
        print("OK",stem,"SVG text, PDF fonts, PNG size, mean RGB gap",round(diff,3))

    def text(self, key, expected):
        assert self.items[key].text==str(expected), (key,expected,self.items[key].text)

    def attr(self, key, name, expected):
        value = self.items[key].get(name)
        if isinstance(expected, str):
            assert value==expected, (key,name,value,expected)
        else:
            assert abs(float(value)-expected)<1e-6, (key,name,value,expected)

    def count(self, prefix, n):
        assert sum(key.startswith(prefix) for key in self.items)==n, prefix
