"""第 60 步共用的作图工具。在项目根目录运行各 60a 至 60e 脚本。"""
import re
import sys
import subprocess
from pathlib import Path
from xml.etree import ElementTree as ET
import pandas as pd

AUDIT = Path("08_sample_audit")
ROOT = AUDIT / "step60"
ORGANS = {"Root": "冠根", "Culm": "茎秆", "Leaf": "叶片", "Flag_Leaf": "旗叶",
          "SAM": "茎尖", "Tiller_Bud": "分蘖芽", "SP": "幼穗 SP8", "Spikelet": "种子"}
INK, MUTED, RULE = "#13323c", "#465f69", "#d6e1e1"
TEAL, BLUE, RED, PALE = "#067568", "#375e9b", "#b64a28", "#edf5f2"
GRAY, LIGHT, PEACH = "#d4dcdf", "#eff3f5", "#fceee7"
CN = "Noto Sans CJK SC, PingFang SC, Microsoft YaHei, sans-serif"
EN = "Liberation Sans, Arial, sans-serif"


def table(name):
    """上游始终读取已验收的 rice，命令行运行名只用于本步骤。"""
    return pd.read_table(AUDIT / name, float_precision="round_trip")


def output(section, names=1):
    args = sys.argv[1:]
    if len(args) != names or not all(re.fullmatch("[A-Za-z0-9_-]+", v) for v in args):
        sys.exit("请提供运行名，例如 rice。" if names==1 else "请提供图表运行名和报告运行名。")
    folder = ROOT / section / args[-1]
    if folder.exists() or folder.is_symlink():
        sys.exit(f"{folder} 已存在，请复检或换新运行名。")
    return folder


def node(parent, tag, key="", **attrs):
    attrs = {k.replace("_", "-"): str(v) for k, v in attrs.items()}
    if key:
        attrs["id"] = key
    return ET.SubElement(parent, tag, attrs)


class Page:
    """1440 × 1018 的横版画布。每张图的标签保留为文字。"""
    def __init__(self, number, section, title, subtitle):
        self.root = ET.Element("svg", xmlns="http://www.w3.org/2000/svg", width="1440",
                               height="1018", viewBox="0 0 1440 1018", role="img")
        node(self.root, "title").text = title
        node(self.root, "desc").text = subtitle
        self.box(0, 0, 1440, 1018, "#ffffff")
        self.box(62, 37, 8, 20, TEAL)
        self.box(75, 29, 8, 28, TEAL)
        self.box(88, 20, 8, 37, TEAL)
        self.text(113, 55, "水稻单细胞图谱    /    样本核查", 20, TEAL, True)
        self.text(1378, 55, section, 20, MUTED, True, "end")
        self.text(62, 124, title, 42, INK, True, key="headline")
        self.text(64, 170, subtitle, 22, MUTED, key="subtitle")
        self.line(62, 195, 1378, 195, RULE, 2)
        self.line(62, 950, 1378, 950, RULE, 2)
        self.text(62, 987, "NIPPONBARE    /    SCENIC     v4.0.0", 18, MUTED, True, latin=True)
        self.text(1378, 987, f"{number:02d}   /   10", 21, INK, True, "end", "page", True)

    def text(self, x, y, s, size=21, color=INK, bold=False, anchor="start", key="", latin=False):
        node(self.root, "text", key, x=x, y=y, fill=color, font_family=EN if latin else CN,
             font_size=size, font_weight=700 if bold else 400, text_anchor=anchor).text = str(s)

    def box(self, x, y, w, h, color, key=""):
        node(self.root, "rect", key, x=x, y=y, width=w, height=h, fill=color)

    def line(self, x, y, a, b, color=RULE, width=1):
        node(self.root, "line", x1=x, y1=y, x2=a, y2=b, stroke=color, stroke_width=width)

    def dot(self, x, y, r, color, key=""):
        node(self.root, "circle", key, cx=x, cy=y, r=r, fill=color)

    def note(self, one, two):
        self.box(62, 820, 1316, 106, PALE)
        self.box(62, 820, 6, 106, TEAL)
        self.text(90, 862, one, 22, INK, True, key="finding")
        self.text(90, 903, two, 20, MUTED, key="limit")

    def save(self, folder, name, png=True):
        svg = folder / (name + ".svg")
        with svg.open("xb") as f:
            ET.ElementTree(self.root).write(f, encoding="utf-8")
        # 直接从同一 SVG 导出 A4 矢量 PDF 和 3600 像素 PNG。转换失败即停止。
        sizes = [("pdf", 842, 595)]
        if png:
            sizes.append(("png", 3600, 2545))
        for fmt, width, height in sizes:
            with svg.with_suffix("." + fmt).open("xb") as f:
                subprocess.run(["/usr/bin/rsvg-convert", "-f", fmt, "-w", str(width),
                                "-h", str(height), svg], stdout=f, check=True)
