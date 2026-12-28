"""52C 在教学目录只读核对第 45–51 步。答案随源码保存，不由处理脚本生成。"""
import csv
import re
from collections import Counter, defaultdict
from pathlib import Path
from sys import exit


def check(condition, message):
    if not condition:
        exit(f"FAIL  52C  {message}")


def read(path):
    if not path.is_file():
        exit(f"缺少 {path}，请先确认所在的教学目录和上一步结果。")
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def pair(r):
    return r["TF"], r["target"]


def index(rows, name):
    result = {pair(r): r for r in rows}
    check(len(result) == len(rows), f"{name} 有重复 TF–target")
    return result


def verify(path, keys, fields):
    # 按编号取值，调换行序不影响结果。不同文件可为同一字段使用不同列名。
    data = index(read(path), path)
    check(data.keys() == keys, f"{path} 名单差异 {data.keys() ^ keys}")
    for k, row in data.items():
        for column, answer in fields.items():
            want = expected[k][answer]
            got = row[column]
            if column == "max_bp" and "NA" not in (got, want):
                got, want = float(got), float(want)  # 图表可将 10.0 写成 10，保留 50.5 的精度。
            check(got == want, f"{path} {k} {column} 应为 {want}，读到 {got}")
    return data


def folder(name):
    return Path("07_validation") / name / "demo52"


expected = index(read(Path(__file__).with_name("expected.tsv")), "expected.tsv")
check(len(expected) == 25 and all(t != g for t, g in expected), "应有 25 条非自身项")
all_keys = set(expected)
graded = {k for k, r in expected.items() if r["grade"] != "NA"}
expanded = {k for k, r in expected.items() if r["grade"] in ("P1", "P2")}
priority = {k for k, r in expected.items() if r["grade"] == "P1"}
primary = {k for k in priority if expected[k]["position_status"] == "SHARED_50"}
robust = {("DEMO_A", "A01"), ("DEMO_B", "B01"), ("DEMO_C", "C01"), ("DEMO_C", "C02")}
limited = {("DEMO_A", "A02")}

# 45–46 同板比较使用严格大于，等于最高值和等于中位数的去向不同。
peaks = verify(folder("dap") / "edges.tsv", all_keys, {"status": "dap_status"})
check(peaks["LOC_Os05g41070", "B01"]["halo_overlap"] == "1", "HALO-GST 重叠")
signals = read(folder("signal") / "by_sample.tsv")
fields = "experiment_mean control_median control_max above_median above_max".split()
for gene, values in [("A05", [6, 4, 6, 1, 0]), ("A11", [4, 4, 6, 0, 0])]:
    case = [r for r in signals if pair(r) == ("DEMO_A", gene) and r["sample_id"] == "SIM02"]
    check(len(case) == 1 and [float(case[0][f]) for f in fields] == values, gene + " 的对照边界")
verify(folder("evidence") / "graded_edges.tsv", graded, {"grade": "grade", "reason": "reason"})

# 47 两条无可用背景，保留原记录。每个有匹配的 TF 独立置换 10,000 次。
enrich = folder("enrichment")
matches = defaultdict(list)
for r in read(enrich / "match/matches.tsv"):
    matches[pair(r)].append(r)
check(matches.keys() == {k for k, r in expected.items() if r["match_status"] != "NA"}, "匹配范围")
for k, rows in matches.items():
    status = expected[k]["match_status"]
    n = 5 if status == "MATCHED" else 1
    check(len(rows) == len({r["gene"] for r in rows}) == n and
          sorted(int(r["rank"]) for r in rows) == list(range(n)) and
          all(r["status"] == status and (r["rank"] == "0") == (r["gene"] == k[1]) for r in rows), k)
draws = defaultdict(list)
for r in read(enrich / "permute/permutation_counts.tsv"):
    draws[r["TF"]].append(int(r["draw"]))
check(set(draws) == {"DEMO_A", "DEMO_B", "DEMO_C"}, "置换 TF")
for tf, numbers in draws.items():
    check(sorted(numbers) == list(range(1, 10001)), tf + " 置换编号")

# 48–49 任意合格峰对和预先固定峰对分别核对。距离保留半碱基。
motif = folder("motif_position")
positions = verify(motif / "position/by_edge.tsv", graded, {"status": "position_status", "max_bp": "max_bp"})
for k, r in positions.items():
    if r["max_bp"] != "NA":
        far = max(float(r["d1_bp"]), float(r["d2_bp"]))
        check(far == float(r["max_bp"]) and int(r["near50"]) == int(far <= 50), f"{k} 峰顶距离")
verify(motif / "centrality/anchors.tsv", expanded, {"near50": "fixed_near50"})
grid = folder("robustness") / "grid"
check(len(read(grid / "grid.tsv")) == 96, "参数组合数")
verify(grid / "stability.tsv", expanded, {f: f for f in ("included", "evaluable", "hits", "primary_hit")})

# 50–51 逐条核对整合表、八份名单和报告，避免数量相同但成员错位。
assayed = {k for k, r in expected.items() if r["dap_status"] not in ("NO_ASSAY", "OUT_OF_SCOPE")}
groups = dict(all=all_keys, assayed=assayed, supported=graded, expanded=expanded,
              priority=priority, motif_supported=primary, robust=robust, limited=limited)
for name, keys in groups.items():
    verify(folder("integration") / (name + "_edges.tsv"), keys, {f: f for f in next(iter(expected.values()))})
report = folder("report")
selection = read(report / "data/A_selection.tsv")
check(len(selection) == 8 and {r["set"]: int(r["edges"]) for r in selection} ==
      {name: len(keys) for name, keys in groups.items()}, "报告筛选数量")
verify(report / "data/H_network.tsv", robust, {"max_bp": "max_bp"})
html = (report / "report.html").read_text(encoding="utf-8")
check("模拟数据练习" in html and "仅供教学" in html and "日本晴" not in html, "缺少教学标识")
rows = re.findall(r"<tr data-edge><td>([^<]+)</td><td>([^<]+)</td>", html)
check(Counter(rows) == Counter(robust), "网页稳健名单")
print("PASS  52C  SIMULATED  edges 25 assayed 23 supported 16 P1 9 primary 7 robust 4 limited 1")
