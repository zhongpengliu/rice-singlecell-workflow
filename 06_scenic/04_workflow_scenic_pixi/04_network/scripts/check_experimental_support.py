"""第 32 步可选复检。只读主表输入，列出所有实验来源配对在哪一环得到或失去支持。"""
import csv
import os
import sys
from collections import defaultdict
from pathlib import Path

for name in ("OMP", "OPENBLAS", "MKL", "NUMBA", "NUMEXPR"):
    os.environ[name + "_NUM_THREADS"] = "1"

import numpy as np
import pandas as pd
from ctxcore.recovery import aucs
from pyscenic.cli.utils import load_adjacencies, load_exp_matrix
from pyscenic.utils import modules_from_adjacencies

if len(sys.argv) != 4:
    sys.exit("用法：check_experimental_support.py adjacencies.tsv expression.loom ctx_main.tsv")
edges, expression, main = map(Path, sys.argv[1:])
lib = Path("02_database/cistarget_filtered")
ranks = pd.read_feather(lib / "MSU7_TSS_up2000_down500.variable.genes_vs_motifs.rankings.feather",
                        use_threads=False).set_index("motifs")
table = pd.read_csv(lib / "motif_annotations_experimental.tbl", sep="\t")
pairs = defaultdict(dict)
for motif, tf, _, _, description in table.itertuples(index=False, name=None):
    fields = dict(s.split("=", 1) for s in description.split() if "=" in s)
    pairs[tf][motif] = fields["grade"], fields["basis"]
if len(table) != 55 or sum(map(len, pairs.values())) != 55 or ranks.shape != (1330, 55986):
    sys.exit("请先核对第 23 步的筛选库和实验来源表。")

# 用完整网络构建模块。先缩小 TF 或边表会改变分位数和模块成员。
expr = load_exp_matrix(str(expression))
network = load_adjacencies(str(edges))
in_grn = set(network.TF)
modules = modules_from_adjacencies(network, expr, min_genes=20)
counts, scores = defaultdict(int), defaultdict(list)
for module in modules:
    tf = module.transcription_factor
    if tf not in pairs:
        continue
    counts[tf] += 1
    genes = ranks.columns.intersection(module.genes, sort=False)
    if len(genes) <= 0.8 * len(module):
        continue
    # 在全部 1,330 个 motif 上计算 NES，然后按编号读取该 TF 的实验来源矩阵。
    area = aucs(ranks[genes], len(ranks.columns), np.ones(len(genes)), 0.05)
    if area.std() == 0:
        continue
    nes = pd.Series((area - area.mean()) / area.std(), index=ranks.index)
    for motif in pairs[tf]:
        scores[tf, motif].append(nes[motif])

# 与已经独立复检的主表对照，保留未达阈值的配对及最高分。表格只打印到标准输出。
reported = defaultdict(list)
csv.field_size_limit(16 * 1024 * 1024)
with main.open() as f:
    rows = csv.reader(f, delimiter="\t")
    if [next(rows)[3] for _ in range(3)] != ["Enrichment", "NES", ""]:
        sys.exit("需要 ctx_main.tsv 的三行表头。")
    for row in rows:
        if row[1] in pairs.get(row[0], {}):
            reported[row[0], row[1]].append(float(row[3]))

result = []
for tf in sorted(pairs):
    for motif, (grade, basis) in sorted(pairs[tf].items()):
        values = scores[tf, motif]
        expected = sorted(x for x in values if x >= 3.0)
        actual = sorted(reported[tf, motif])
        if len(expected) != len(actual) or not np.allclose(expected, actual, rtol=1e-9, atol=1e-12):
            sys.exit(f"{tf} {motif} 与主表不符。")
        if tf not in expr.columns:
            state = "NO_EXPRESSION_ROW"
        elif tf not in in_grn:
            state = "NO_GRN_EDGE"
        elif not counts[tf]:
            state = "NO_MODULE"
        elif not values:
            state = "NO_SCORE"
        else:
            state = "ENRICHED" if actual else "BELOW_NES"
        result.append([tf, motif, grade, basis, counts[tf], len(values),
                       max(values) if values else "NA", len(actual), state])

out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
out.writerow("TF motif grade basis n_modules n_scored best_nes n_hits status".split())
out.writerows(result)
print(f"PASS  32  experimental support  TF {len(pairs)}  pairs {len(result)}", file=sys.stderr)
