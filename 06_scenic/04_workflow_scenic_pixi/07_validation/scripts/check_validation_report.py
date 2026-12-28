"""51 只读复检。从上游明细复算 A-H，不调用绘图或报告脚本。
用法  check_validation_report.py rice 07_validation/report/rice [--plots-only]
"""
import base64
import csv
import math
import re
import struct
import zlib
from collections import Counter, defaultdict
from html import unescape
from itertools import product
from pathlib import Path
from sys import argv, exit
from xml.etree import ElementTree

if len(argv) not in (3, 4) or (len(argv) == 4 and argv[3] != "--plots-only"):
    exit(__doc__)
run, out = argv[1], Path(argv[2])
v = Path("07_validation")
names = "A_selection B_coverage C_grades D_enrichment E_distance F_sensitivity G_exclusion H_network".split()


def require(ok, message):
    if not ok:
        exit(message)


def read(path):
    with path.open(encoding="utf-8") as f:
        yield from csv.DictReader(f, delimiter="\t")


def check(name, cols, expected, nkeys=1):
    path = out / "data" / (name + ".tsv")
    with path.open(encoding="utf-8") as f:
        rows = csv.reader(f, delimiter="\t")
        fields = cols.split()
        require(next(rows, []) == fields, f"{name} 表头不符")
        want = {tuple(map(str, r[:nkeys])): r for r in expected}
        require(len(want) == len(expected), f"{name} 上游主键重复")
        for row in rows:
            key = tuple(row[:nkeys])
            require(len(row) == len(fields) and key in want, f"{name} 重复、多余或残缺 {key}")
            for field, actual, ref in zip(fields, row, want.pop(key)):
                if isinstance(ref, float):
                    ok = math.isclose(float(actual), ref, rel_tol=1e-10)
                else:
                    ok = actual == str(ref)
                require(ok, f"{name} {key} 列 {field} 不符")
        require(not want, f"{name} 缺少记录")
    print(name, len(expected), "OK")


def ratio(a, b):
    return a/b if b else "NA"


# A、B、C 从 50 的全表重新划分，不读它的汇总或子集。
edges = list(read(v / "integration" / run / "all_edges.tsv"))
keys = {(r["TF"], r["target"]) for r in edges}
require(len(edges) == len(keys) > 0 and all(t != g for t, g in keys), "总表主键错误")
status, grade = defaultdict(list), defaultdict(list)
for r in edges:
    status[r["dap_status"]].append(r)
    grade[r["grade"]].append(r)
    if r["grade"] != "NA":
        d1, d2, far = r["d1_bp"], r["d2_bp"], r["max_bp"]
        require((d1 == d2 == far == "NA") or
                ("NA" not in (d1, d2, far) and min(float(d1), float(d2)) >= 0 and
                 max(float(d1), float(d2)) == float(far)), "两段距离不符")
    q_value = r["tf_pos_p1_q_BH"]
    flag = "NA" if q_value == "NA" else str(int(float(q_value) <= .05))
    require(flag == r["tf_pos_p1_pass"], "TF 位置检验标记不符")
levels = ["P1", "P2", "P3", "P4"]
assayed = [r for r in edges if r["dap_status"] not in ("NO_ASSAY", "OUT_OF_SCOPE")]
supported = [r for r in edges if r["grade"] in levels]
primary = [r for r in grade["P1"] if r["max_bp"] != "NA" and float(r["max_bp"]) <= 50]
robust = [r for r in primary if r["included"] == r["evaluable"] == r["hits"] == "96"]
limited = [r for r in primary if r["included"] == "96" and r["evaluable"] == r["hits"] == "64"]


def counts(name, group):
    return [name, len(group), len({r["TF"] for r in group}), len({r["target"] for r in group})]


a = dict(all=edges, assayed=assayed, supported=supported, expanded=grade["P1"]+grade["P2"],
         priority=grade["P1"], motif_supported=primary, robust=robust, limited=limited)
b = ["NO_ASSAY", "OUT_OF_SCOPE", "NO_OVERLAP", "INTERVAL_ONLY", "SUMMIT_ONE", "SUMMIT_MULTI", "COLD_OVERLAP"]
check(names[0], "set edges TFs targets", [counts(k, rows) for k, rows in a.items()])
check(names[1], "set edges TFs targets", [counts("assayed", assayed)] + [counts(k.lower(), status[k]) for k in b])
check(names[2], "grade edges TFs targets", [counts(k, grade[k]) for k in levels])

# D 从原匹配组重算背景期望，从每次置换的计数重算区间及四项指标共同校正的 q。
base = v / "enrichment" / run / "permute"
metrics = ["P1", "expanded", "supported", "summit_multi"]
matched, observed, expected = Counter(), Counter(), Counter()
tfs = set()
for r in read(base / "pairs.tsv"):
    t = r["TF"]
    tfs.add(t)
    k = int(r["controls"])
    if not k:
        continue
    if r["rank"] == "0":
        matched[t] += 1
        for m in metrics:
            observed[t,m] += int(r[m])
    else:
        expected[t] += int(r["P1"])/k
null = defaultdict(list)
draws = defaultdict(set)
for r in read(base / "permutation_counts.tsv"):
    tf, draw = r["TF"], int(r["draw"])
    require(matched[tf] and draw > 0 and draw not in draws[tf], "置换编号重复或 TF 不符")
    draws[tf].add(draw)
    for m in metrics:
        null[tf,m].append(int(r[m]))
require(len({len(ids) for ids in draws.values()}) <= 1 and
        all(max(ids) == len(ids) for ids in draws.values()), "置换次数不一致或缺号")
p = {}
for key, vals in null.items():
    p[key] = (1 + sum(n >= observed[key] for n in vals))/(1 + len(vals))
q = {}
adj = 1.0
for i, key in enumerate(sorted(p, key=p.get, reverse=True)):
    adj = min(adj, p[key]*len(p)/(len(p)-i))
    q[key] = adj
d = []
for t in sorted(tfs):
    vals = sorted(null[t,"P1"])
    n, obs = len(vals), observed[t,"P1"]
    require(bool(n) == bool(matched[t]), f"置换记录不符 {t}")
    low, high = (vals[math.ceil(n*f)-1] if n else "NA" for f in (0.025, 0.975))
    d.append([t, matched[t], obs, expected[t] if n else "NA", low, high,
              ratio(obs, expected[t]), q.get((t,"P1"), "NA")])
check(names[3], "TF matched observed background_expected null_low null_high fold_background q_BH", d)

# E 独立读取两段距离。未找到共同位点的边不能按零距离计算。
distance = []
for level in levels + ["ALL"]:
    subset = supported if level == "ALL" else grade[level]
    bins = [0]*7
    for r in subset:
        if r["d1_bp"] == r["d2_bp"] == "NA":
            bins[6] += 1
        else:
            far = max(float(r["d1_bp"]), float(r["d2_bp"]))
            bins[sum(far > bp for bp in (10,25,50,100,200))] += 1
    distance.append([level, len(subset), *bins])
check(names[4], "grade edges le10 bp10_25 bp25_50 bp50_100 bp100_200 gt200 no_shared", distance)

# F 逐条比较固定峰对和任一合格峰对的距离，分别统计两种染色体范围。
rows = list(read(v / "robustness" / run / "grid/by_edge.tsv"))
settings = product(("max","median"), ("any","fixed"), ("all","main"),
                   ("1e-3","1e-4","1e-5"), (25,50,100,200))
grid = []
totals = defaultdict(Counter)
require(len({(r["TF"],r["target"],r["rule"],r["p_limit"]) for r in rows}) == len(rows), "参数表主键重复")
for rule, mode, scope, limit, bp in settings:
    group = [r for r in rows if r["rule"] == rule and r["p_limit"] == limit
             and (scope == "all" or r["chrom"] not in ("ChrSy","ChrUn"))]
    evaluable = hits = 0
    for r in group:
        distance_bp = r[mode+"_bp"]
        ok = int(r["evaluable"])
        hit = distance_bp != "NA" and float(distance_bp) <= bp
        require(ok in (0, 1) and hit <= ok, "无法评估的关系被计为命中")
        totals[r["TF"], r["target"]].update(included=1, evaluable=ok, hits=int(hit))
        evaluable += ok
        hits += hit
    grid.append([rule, mode, scope, limit, bp, len(group), evaluable, hits])
require(set(totals) == {(r["TF"],r["target"]) for r in a["expanded"]}, "参数表与 P1、P2 主键不符")
for r in a["expanded"]:
    counts49 = totals[r["TF"], r["target"]]
    require(all(counts49[k] == int(r[k]) for k in ("included","evaluable","hits")), "逐条稳健性不符")
check(names[5], "rule pair_mode scope p_limit radius_bp eligible evaluable hits", grid, 5)

# G 从原匹配组和 48C 的峰内可用位置数重建两个不同的参照模型。
anchors = [r for r in read(v / "motif_position" / run / "centrality/anchors.tsv") if r["grade"] == "P1"]
freq = Counter(r["TF"] for r in primary)
top = sorted(freq, key=lambda t: (-freq[t], t))[:2]
omit = [("full", [])] + [("leave_one", [t]) for t in sorted(tfs)]
if len(top) == 2:
    omit.append(("leave_top2", top))
g = []
for label, exclude in omit:
    keep = tfs - set(exclude)
    a0 = [r for r in anchors if r["TF"] in keep]
    bg = ratio(sum(observed[t,"P1"] for t in keep), sum(expected[t] for t in keep))
    pos = ratio(sum(int(r["near50"]) for r in a0),
                math.fsum(int(r["near_positions"])/int(r["valid_positions"]) for r in a0))
    g.append([label, ",".join(exclude) or "-", bg, pos])
check(names[6], "scenario excluded background_fold position_fold", g, 2)

# H 由总表中的纳入、可评估和命中次数恢复名单，逐项核对位点和 TF 级检验标记。
h_cols = "TF target motif_id chrom site_start0 site_end0 max_bp tf_pos_p1_pass"
network = [[r[f] if f != "max_bp" else float(r[f]) for f in h_cols.split()] for r in robust]
check(names[7], h_cols, network, 2)

# 文件检查只针对本项目的 Cairo 输出。PDF 1.7 可能把页对象放在压缩流中。
def check_pdf(path, n):
    data = path.read_bytes()
    require(data.startswith(b"%PDF-") and data.rstrip().endswith(b"%%EOF"), f"PDF 不完整 {path}")
    parts = [data]
    for match in re.finditer(rb"/Type\s*/ObjStm\b[^<>]*>>\s*stream\r?\n", data):
        parts.append(zlib.decompress(data[match.end():]))
    require(sum(len(re.findall(rb"/Type\s*/Page\b", part)) for part in parts) == n,
            f"PDF 页数不符 {path}")


def check_png(path):
    data = path.read_bytes()
    require(data.startswith(b"\x89PNG\r\n\x1a\n") and data[12:16] == b"IHDR"
            and struct.unpack(">II",data[16:24]) == (3000,2100), f"PNG 尺寸不符 {path}")
    i, payload = 8, []
    while i < len(data):
        n = int.from_bytes(data[i:i+4], "big")
        code = data[i+4:i+8]
        block = data[i+8:i+8+n]
        if code == b"IDAT":
            payload.append(block)
        i += n+12
    require(i == len(data) and code == b"IEND" and len(zlib.decompress(b"".join(payload))) > 3000*2100,
            f"PNG 数据不完整 {path}")


check_pdf(out / "validation.pdf", 9)
svg = []
for name in names:
    stem = out / "figures" / name
    check_pdf(stem.with_suffix(".pdf"), 1)
    check_png(stem.with_suffix(".png"))
    data = stem.with_suffix(".svg").read_bytes()
    root = ElementTree.fromstring(data)
    require(root.tag.endswith("}svg") and list(map(float,root.get("viewBox","").split())) == [0,0,720,504]
            and len(root.findall(".//{*}path")) > 10, f"SVG 图形不符 {name}")
    svg.append(data)
require(len(set(svg)) == 8, "有重复的 SVG")
print("PASS  51A  tables 8 figures 24 pages 9")
if len(argv) == 4:
    exit(0)



# 51B 不运行报告生成器。按上游重算的结果检查正文和明细，逐字节核对内嵌图件。
html = (out / "report.html").read_text(encoding="utf-8")
require(html.endswith("</html>") and not re.search(r'(src|href)="(?!#|data:)', html), "报告残缺或含外部链接")
images = re.findall(r'<img data-panel="(.)" [^>]*src="data:image/svg\+xml;base64,([^"]+)"', html)
require([letter for letter, _ in images] == list("ABCDEFGH"), "报告图号或顺序不符")
for (letter, image), data in zip(images, svg):
    require(base64.b64decode(image, validate=True) == data, f"报告图 {letter} 不符")
files = re.findall(r'href="data:application/pdf;base64,([^"]+)"', html)
require(len(files) == 1 and base64.b64decode(files[0], validate=True) == (out / "validation.pdf").read_bytes(),
        "报告内嵌图册不符")

# 确认每个数字的语义，避免统计数恰好相同时混淆分母。
def multiple(x):
    return "NA" if x == "NA" else f"{x:.2f} 倍"


by_flag = Counter(r["tf_pos_p1_pass"] for r in robust)
at50 = {(r[1],r[3]): r for r in grid if r[0] == "max" and r[2] == "all" and r[4] == 50}
strict = at50["any","1e-5"]
values = dict(stable=len(robust), total=len(primary),
              share=f"{len(robust)/len(primary):.1%}" if primary else "NA",
              tfs=len({r["TF"] for r in robust}), targets=len({r["target"] for r in robust}),
              all=len(edges), primary=len(primary), limited=len(limited), assayed=len(assayed),
              miss=len(status["NO_OVERLAP"]), absent=len(status["NO_ASSAY"]),
              graded=len(supported), p1=len(grade["P1"]), matched=sum(matched.values()),
              observed=sum(r[2] for r in d), tested=sum(r[1] > 0 for r in d),
              passed=sum(r[1] > 0 and r[2] > r[3] and r[7] < .05 for r in d),
              near=sum(distance[-1][2:5]), missing=distance[-1][-1], fixed=at50["fixed","1e-4"][-1],
              loose=at50["any","1e-3"][-1], main=len(primary), strict=strict[-1],
              scan=strict[-2], eligible=strict[-3], bg=multiple(g[0][2]), pos=multiple(g[0][3]),
              yes=by_flag["1"], no=by_flag["0"], na=by_flag["NA"])
if values["tfs"] >= 2:
    values["top"] = sum(n for _, n in Counter(r["TF"] for r in robust).most_common(2))
if g[-1][0] == "leave_top2":
    values.update(drop_bg=multiple(g[-1][2]), drop_pos=multiple(g[-1][3]))
labels = re.findall(r'<b data-key="(\w+)">([^<]+)</b>', html)
require(len(labels) == len(values) == len(dict(labels)), "报告摘要项缺失或重复")
for name, label in labels:
    expected = values[name]
    require(label == (f"{expected:,}" if isinstance(expected, int) else str(expected)), f"报告数字不符 {name}")

entries = re.findall(r"<tr data-edge>(.*?)</tr>", html)
require(len(entries) == len(network), "报告稳健关系行数不符")
wanted = {tuple(r[:2]): r for r in network}
for entry in entries:
    cells = [unescape(text) for text in re.findall(r"<td>(.*?)</td>", entry)]
    ref = wanted.pop(tuple(cells[:2]), None)
    require(len(cells) == 8 and ref and cells[:6] == ref[:6] and float(cells[6]) == ref[6]
            and cells[7] == {"0":"q > 0.05", "1":"q ≤ 0.05", "NA":"未检验"}[ref[7]], "报告关系或位点不符")
print("PASS  51B  figures 8 pages 9 edges", len(network), "limited", len(limited))
