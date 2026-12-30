"""第 65 步的图形原语、配色、输入位置和导出。各作图脚本分别运行。"""
import csv
import re
import subprocess
import sys
from pathlib import Path
from xml.etree import ElementTree as ET

MODULE = Path("09_candidate_prioritization/v2")
RUN = sys.argv[1] if len(sys.argv)>1 else ""  # 图件与第 61–64 步使用同一运行名。
ROOT = MODULE/"step65_visualization"
G = MODULE/"step64_integration/graded"/RUN
E = MODULE/"step64_integration/evidence"/RUN
INK, SUB, RULE = "#112f38", "#475f68", "#d2dfe0"
TEAL, BLUE, RUST = "#007567", "#3859a0", "#b34421"
MINT, ICE, WARM, PALE = "#e1f3ec", "#e9eefb", "#fff0e6", "#f1f5f5"
GRADES = {"G1": TEAL, "G2": BLUE, "G3": "#85abb0", "G4": "#d4e0e2", "GU": "#8a667f"}
CN = "Noto Sans CJK SC, PingFang SC, Microsoft YaHei, sans-serif"
EN = "Liberation Sans, Arial, sans-serif"
MONO = "Liberation Mono, Menlo, monospace"


def require(ok, item):
    if not ok:
        sys.exit("请核对 " + str(item))


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def output(name, count=1):
    args = sys.argv[1:]
    require(len(args) == count and all(re.fullmatch("[A-Za-z0-9][A-Za-z0-9_-]*", a) for a in args),
            f"{count} 个运行名，例如 "+ " ".join(["rice"]*count))
    dest = ROOT/name/args[-1]
    if dest.exists() or any(p.is_symlink() for p in (ROOT, dest.parent, dest)):
        sys.exit(f"{dest} 已存在或指向链接，请直接复检或换新运行名。")
    return dest


def review():
    # 网络和类型图使用相同顺序，先按 TF 分组，组内按进入路径及原查阅顺序排列。
    data = read(G/"review.tsv")
    keys = {(r["TF"], r["target"]) for r in data}
    require(len(keys) == len(data) == len({r["target"] for r in data}) == 14
            and sum(int(r["first_review"]) for r in data) == 11, "第 64 步两份名单")
    return sorted(data, key=lambda r: (r["first_review"] != "1", -sum(t["TF"] == r["TF"] for t in data),
                                       r["TF"], r["path"], r["strict_rss_types"], int(r["review_order"])))


def add(parent, name, key="", **attrs):
    attrs = {k.replace("_", "-"): str(v) for k, v in attrs.items()}
    if key:
        attrs["id"] = key
    return ET.SubElement(parent, name, attrs)


class Page:
    """A4 横向。SVG 的文字和数据图元均可单独核查。"""
    def __init__(self, number, section, title, sub):
        self.root = ET.Element("svg", xmlns="http://www.w3.org/2000/svg", width="1600", height="1131",
                               viewBox="0 0 1600 1131", role="img")
        self.layer = self.root
        add(self.root, "title").text = title
        add(self.root, "desc").text = sub
        self.box(0, 0, 1600, 1131, "#ffffff")
        # 稻穗图标
        self.path("M77 65 Q82 39 112 30", TEAL, 3)
        for x, y, deg in [(80,48,-28),(91,38,-12),(104,32,46),(92,53,57),(104,43,60)]:
            add(self.root, "ellipse", cx=x, cy=y, rx=3.6, ry=8, fill=TEAL, transform=f"rotate({deg} {x} {y})")
        self.txt(134, 60, "水稻单细胞图谱     /     候选调控关系", 20, TEAL, True)
        self.txt(1528, 60, section, 20, SUB, True, "end", "section")
        self.txt(70, 133, title, 44, INK, True, key="headline")
        self.txt(73, 181, sub, 23, SUB, key="subtitle")
        self.line(72, 209, 1528, 209, RULE, 2)
        self.line(72, 1054, 1528, 1054, RULE, 1.6)
        self.txt(72, 1094, "NIPPONBARE     /     SCENIC    v4.0.0     /     65", 17, SUB, True, font=EN)
        self.txt(1528, 1094, f"{number:02d}    /    10", 19, INK, True, "end", "page", EN)

    def txt(self, x, y, value, size=21, color=INK, bold=False, align="start", key="", font=CN):
        add(self.layer, "text", key, x=x, y=y, font_family=font, font_size=size, fill=color,
            text_anchor=align, font_weight=700 if bold else 400).text = str(value)

    def box(self, x, y, w, h, color, key="", radius=0):
        add(self.layer, "rect", key, x=x, y=y, width=w, height=h, fill=color, rx=radius)

    def line(self, x, y, xx, yy, color=RULE, width=1.5, key="", dash="none"):
        add(self.layer, "line", key, x1=x, y1=y, x2=xx, y2=yy, stroke=color, stroke_width=width,
            stroke_dasharray=dash)

    def path(self, data, stroke, width=2, key="", fill="none", dash="none"):
        add(self.layer, "path", key, d=data, stroke=stroke, stroke_width=width, fill=fill,
            stroke_dasharray=dash, stroke_linejoin="round")

    def dot(self, x, y, radius, fill, key="", edge="none", width=2):
        add(self.layer, "circle", key, cx=x, cy=y, r=radius, fill=fill, stroke=edge, stroke_width=width)

    def gene(self, r):
        self.layer = add(self.root, "g", data_target=r["target"], data_tf=r["TF"], data_first=r["first_review"])

    def end(self):
        self.layer = self.root

    def note(self, main, detail):
        self.box(72, 951, 6, 77, TEAL)
        self.txt(98, 978, main, 23, INK, True, key="finding")
        self.txt(98, 1020, detail, 20, SUB, key="limit")

    def save(self, dest, name, png=True):
        svg = dest/(name+".svg")
        with svg.open("xb") as f:
            ET.ElementTree(self.root).write(f, encoding="utf-8")
        # 从同一 SVG 导出固定版式 PDF 和高清 PNG。外部命令失败即停止。
        sizes = [("pdf", 842, 595)]
        if png:
            sizes.append(("png", 3600, 2545))
        for fmt, width, height in sizes:
            with svg.with_suffix("."+fmt).open("xb") as f:
                subprocess.run(["/usr/bin/rsvg-convert", "-f", fmt, "-w", str(width),
                                "-h", str(height), svg], stdout=f, check=True)
