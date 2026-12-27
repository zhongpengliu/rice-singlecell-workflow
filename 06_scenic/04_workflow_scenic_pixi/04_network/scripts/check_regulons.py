"""第 34 步独立复检。由 ctx 各模块重建并集、最大权重、来源和两种基因集文件。"""
import csv
import sys
from ast import literal_eval
from collections import defaultdict
from pathlib import Path

if len(sys.argv) != 4:
    sys.exit("用法：check_regulons.py ctx_main.tsv auc.csv 04_network/regulons/rice")
ctx, auc, out = map(Path, sys.argv[1:])
csv.field_size_limit(16 * 1024 * 1024)
weights, evidence = defaultdict(dict), defaultdict(set)
with ctx.open() as f:
    reader = csv.reader(f, delimiter="\t")
    for _ in range(3):
        next(reader)
    for tf, motif, _, _, _, _, desc, context, pairs, _ in reader:
        if "activating" not in literal_eval(context[10:-1]) or not desc.startswith("grade="):
            sys.exit("需要带证据等级的正调控结果。")
        for g, w in literal_eval(pairs):
            weights[tf][g] = max(w, weights[tf].get(g, 0))
            evidence[tf, g].add(f"{motif}:{desc.split()[0][6:]}")
names = sorted(weights)
with auc.open() as f:
    if not names or next(csv.reader(f)) != ["Cell"] + [t + "(+)" for t in names]:
        sys.exit("AUCell 的列与 ctx 不一致。")

summary, pairs, gmt, txt = [], [], [], []
for tf in names:
    values = weights[tf]
    order = sorted(values, key=lambda x: (-values[x], x))
    n = len(order)
    label = tf + "(+)"
    summary.append([label, tf, str(n), str(len(set(order) - {tf})), str(int(n >= 10)), ",".join(order)])
    for target in order:
        pairs.append([label, tf, target, str(values[target]), str(int(target == tf)),
                      ",".join(sorted(evidence[tf, target]))])
    if n >= 10:
        start = [tf + "(" + str(n) + "g)", "SCENIC_activating"]
        gmt.append(start + order)
        txt.append(start + [",".join(order)])
for name, expected in [
    ("regulons.tsv", ["regulon TF n_members n_nonself in_gmt genes".split()] + summary),
    ("members.tsv", ["regulon TF target weight is_self motif_grade".split()] + pairs),
    ("regulons.gmt", gmt), ("regulons.txt", txt)
]:
    with (out / name).open() as f:
        if list(csv.reader(f, delimiter="\t")) != expected:
            sys.exit(f"{name} 的顺序、记录或内容与 ctx 不符。")
print(f"PASS  34  regulons {len(names)}  members {len(pairs)}  self {sum(t in weights[t] for t in names)}  GMT {len(gmt)}")
