"""49D 固定原匹配组，逐个排除 TF，另排除主名单中贡献最多的两个 TF。看 background.tsv 和 position.tsv。
用法  49_leave_tf_out.py rice grid目录 chance目录 07_validation/robustness/rice/influence
"""
import csv
import math
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from sys import argv, exit

if len(argv) != 5:
    exit(__doc__)
run = argv[1]
grid, chance, out = map(Path, argv[2:])
if out.exists() or out.is_symlink():
    exit(f"{out} 已存在，请复检或换目录。")
val = Path("07_validation")
prior = val / "enrichment" / run
limits = ("1e-3", "1e-4", "1e-5")
radii = (25, 50, 100, 200)
rules = ("max", "median")
scopes = ("all", "main")


def read(path):
    with path.open() as f:
        yield from csv.DictReader(f, delimiter="\t")


def write(name, fields, rows):
    with (out / name).open("x", newline="") as f:
        table = csv.writer(f, delimiter="\t", lineterminator="\n")
        table.writerow(fields.split())
        table.writerows(rows)


def key(r):
    return r["TF"], r["target"]


# 1. 从 47C 的原匹配组重算观察和期望。组内每个背景占 1/k，未匹配组不参与倍数。
chrom = {r["gene"]: r["chrom"] for r in read(prior / "match/features.tsv")}
groups = defaultdict(list)
for r in read(prior / "permute/pairs.tsv"):
    groups[key(r)].append(r)
tfs = sorted({tf for tf, target in groups})
background = defaultdict(list)
for (tf, target), rows in groups.items():
    case, *controls = sorted(rows, key=lambda r: int(r["rank"]))
    if (case["rank"] != "0" or case["gene"] != target or len(controls) != int(case["controls"])
            or bool(controls) != (case["status"] == "MATCHED")):
        exit(f"第 47 步匹配组不完整 {tf} {target}")
    region = chrom[target]
    special = region in ("ChrSy", "ChrUn")
    if any((chrom[r["gene"]] in ("ChrSy", "ChrUn")) != special for r in controls):
        exit(f"匹配组混合了不同染色体范围 {tf} {target}")
    for rule, field in [("max","P1"), ("median","expanded")]:
        expect = sum(int(c[field]) for c in controls)/len(controls) if controls else None
        for scope in scopes:
            if scope == "main" and special:
                continue
            background[rule, scope].append((tf, int(case[field]), expect))

# 2. 按事先固定的 P1、任一峰对、1e-4、50 bp 全部序列计数。仅在这里挑选一次前两名。
primary = Counter(r["TF"] for r in read(grid / "stability.tsv") if r["primary_hit"] == "1")
leaders = sorted(primary, key=lambda t: (-primary[t], t))[:2]
if not groups or not primary.keys() <= set(tfs):
    exit("请核对第 47、49 步 TF 范围。")
scenarios = [("full", ())] + [("leave_one", (tf,)) for tf in tfs]
if len(leaders) == 2:
    scenarios.append(("leave_top2", tuple(leaders)))


def ratio(x, n):
    return x/n if n else "NA"


def pct(x, n):
    return 100*x/n if n else "NA"


prior_summary = {r["endpoint"]: r for r in read(prior / "permute/summary.tsv")}
bg_rows = []
for rule, scope in product(rules, scopes):
    for name, omit in scenarios:
        rows = [r for r in background[rule, scope] if r[0] not in omit]
        matched = [(hit, p) for tf, hit, p in rows if p is not None]
        observed = sum(hit for hit, p in matched)
        expected = math.fsum(p for hit, p in matched)
        if name == "full" and scope == "all":
            old = prior_summary["P1" if rule == "max" else "expanded"]
            if (int(old["matched"]) != len(matched) or int(old["observed"]) != observed
                    or not math.isclose(float(old["background_expected"]), expected, rel_tol=1e-10)):
                exit(f"第 47 步基准不符 {rule}")
        bg_rows.append([rule, scope, name, ",".join(omit) or "-", len(rows), len(matched), observed,
                        expected, ratio(observed, expected)])

# 3. 逐个设置按边汇总。固定参考峰才有对应的位置模型，任一峰对只比较命中率。
probs = {}
for r in read(chance / "by_anchor.tsv"):
    k = key(r), r["rule"], r["p_limit"], int(r["radius_bp"])
    if k in probs:
        exit(f"重复的参考峰记录 {k}")
    probs[k] = float(r["chance"])
by_group = defaultdict(list)
for r in read(grid / "by_edge.tsv"):
    if r["TF"] not in tfs:
        exit("第 47、49 步 TF 不一致。")
    for scope in scopes:
        if scope == "main" and r["chrom"] in ("ChrUn", "ChrSy"):
            continue
        by_group[r["rule"], scope, r["p_limit"]].append(r)


def totals(items, mode):
    n = len(items)
    evaluable = sum(valid for valid, hit, prob in items)
    found = sum(hit for valid, hit, prob in items)
    expect = math.fsum(prob for valid, hit, prob in items) if mode == "fixed" else None
    return [n, evaluable, found, pct(found, n), pct(found, evaluable),
            expect if expect is not None else "NA", ratio(found, expect)]


position, breakdown = [], []
for row in read(grid / "grid.tsv"):
    rule, mode, scope, p, radius = (row[k] for k in ("rule","pair_mode","scope","p_limit","radius_bp"))
    setting = [rule, mode, scope, p, radius]
    data = defaultdict(list)
    for r in by_group[rule, scope, p]:
        bp = r[mode+"_bp"]
        hit = int(bp != "NA" and float(bp) <= int(radius))
        prob = probs[key(r), rule, p, int(radius)] if mode == "fixed" else None
        data[r["TF"]].append((int(r["evaluable"]), hit, prob))

    for tf in sorted(data):
        breakdown.append([*setting, tf, *totals(data[tf], mode)])
    for name, omit in scenarios:
        kept = [item for tf in data if tf not in omit for item in data[tf]]
        values = totals(kept, mode)
        if name == "full" and values[:3] != [int(row[k]) for k in ("eligible","evaluable","hits")]:
            exit(f"未复原 49B 计数 {setting}")
        position.append([*setting, name, ",".join(omit) or "-", *values])

out.mkdir(parents=True)
header = "rule pair_mode scope p_limit radius_bp "
fields = "eligible evaluable hits hit_pct evaluable_pct expected fold"
write("background.tsv", "rule scope scenario excluded candidates matched hits background_expected fold", bg_rows)
write("position.tsv", header+"scenario excluded "+fields, position)
write("by_tf.tsv", header+"TF "+fields, breakdown)
print("DONE  49D  TFs",len(tfs),"scenarios",len(scenarios),"leaders",",".join(leaders))
print(out / "background.tsv",out / "position.tsv")
