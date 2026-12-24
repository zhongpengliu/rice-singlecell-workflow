#!/usr/bin/env python3
"""05-2：独立验证排序库（只读，不改任何文件）。在 pySCENIC 0.12.1 容器里运行，用 ctx 实际用的 ctxcore 读取。

输入（config.yaml）：outputs.rankings、inputs.tss_fasta、inputs.combined_reference、outputs.tss、
                    parameters.rankings.db_prefix；比较对象 parameters.rankings.compare_with（旧版排序库目录，可选）；
                    expression_check_loom（可选：旧版表达矩阵 loom，只用来核对基因 ID 格式）。
输出（config.yaml）：outputs.rankings_validation；查看 validation_report.txt。

检查：
1. ctxcore FeatherRankingDatabase 能打开（ctx 就是这样读的），形状 = motif 数 × TSS 基因数；
2. motif 集合 = 04 motifs_list；基因集合 = TSS FASTA 序列名 = 01 gene_id_map 的 scenic_gene_id；
3. 没有缺失值；每个 motif 的排名正好是 0…N−1 的一个排列；
4. 排名与分数方向一致：按排名从前到后，分数不增（分数高 → 排名靠前）；
5. 与旧版排序库比较：形状、基因集合、共有 motif 的 CRM 分数是否完全相同、排名完全相同的 motif 数；
6. 表达矩阵基因 ID 与 TSS 基因 ID 格式一致（LOC-Os…），重合多少。
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config_utils import load_config, new_output_dir

import csv
import numpy as np
import pandas as pd
import pyarrow.feather as pf
from ctxcore.rnkdb import FeatherRankingDatabase

cfg = load_config()
params = cfg["parameters"]["rankings"]
db_dir = Path(cfg["outputs"]["rankings"])
prefix = db_dir / params["db_prefix"]
rank_file = Path(f"{prefix}.genes_vs_motifs.rankings.feather")
score_file = Path(f"{prefix}.genes_vs_motifs.scores.feather")
for p in (rank_file, score_file):
    if not p.is_file():
        raise FileNotFoundError(p)
step_out = new_output_dir(cfg["outputs"]["rankings_validation"])

failures, report = [], []

fasta = Path(cfg["inputs"]["tss_fasta"])
fasta_genes = [
    l[1:].split()[0] for l in fasta.read_text().splitlines() if l.startswith(">")
]
import re

if len(set(fasta_genes)) != len(fasta_genes) or not all(
    re.fullmatch(r"LOC-Os[0-9]{2}g[0-9]{5}", g) for g in fasta_genes
):
    raise ValueError("Invalid/duplicate canonical TSS IDs")
motif_list = [
    l.strip()
    for l in (Path(cfg["inputs"]["combined_reference"]) / "motifs_list.txt")
    .read_text()
    .splitlines()
    if l.strip()
]

# 1. ctxcore 读取
db = FeatherRankingDatabase(str(rank_file), name=rank_file.name.split(".")[0])
ranks = db.load_full()  # DataFrame：行 = motif，列 = 基因
report.append(
    f"ctxcore 读取：{type(db).__name__}，total_genes={db.total_genes}，形状 {ranks.shape[0]} motif × {ranks.shape[1]} 基因"
)
report.append(
    f"文件格式：{rank_file.open('rb').read(6).decode(errors='replace')}（ARROW1 = feather v2）；排名数据类型 {sorted({str(t) for t in ranks.dtypes})}"
)

# 2. ID 集合
if set(ranks.index) != set(motif_list) or len(ranks.index) != len(motif_list):
    failures.append("排序库 motif 与 motifs_list 不一致")
if set(ranks.columns) != set(fasta_genes) or len(ranks.columns) != len(fasta_genes):
    failures.append("排序库基因与 TSS FASTA 不一致")
report.append(
    f"motif {len(ranks.index)}（= motifs_list {len(motif_list)}）；基因 {len(ranks.columns)}（= TSS FASTA {len(fasta_genes)}）"
)

# 3. 缺失值、排列
values = ranks.to_numpy()
if pd.isna(values).any():
    failures.append("排名有缺失值")
n = values.shape[1]
is_perm = (np.sort(values, axis=1) == np.arange(n)[None, :]).all(axis=1)
if not is_perm.all():
    failures.append(f"{(~is_perm).sum()} 个 motif 的排名不是 0…{n - 1} 的排列")
report.append(
    f"缺失值：{'无' if not pd.isna(values).any() else '有'}；排名是 0…{n - 1} 排列的 motif：{is_perm.sum()}/{len(is_perm)}"
)

# 4. 排名与分数方向一致
scores = pf.read_feather(score_file).set_index("motifs").loc[ranks.index, ranks.columns]
s = scores.to_numpy()
if np.isnan(s).any():
    failures.append("分数有缺失值")
order = np.argsort(values, axis=1)
s_sorted = np.take_along_axis(s, order, axis=1)
monotone = (np.diff(s_sorted, axis=1) <= 0).all(axis=1)
if not monotone.all():
    failures.append(f"{(~monotone).sum()} 个 motif 的排名与分数方向不一致")
uninformative = np.ptp(s, axis=1) == 0
if uninformative.any():
    failures.append(
        f"{int(uninformative.sum())} motifs have no score discrimination; review before using rank tie noise"
    )
zero_frac = (s == 0).mean(axis=1)
report.append(f"排名与分数方向一致的 motif：{monotone.sum()}/{len(monotone)}")
report.append(
    f"每个 motif 分数为 0 的基因比例（同分，靠 seed 打破）：中位数 {np.median(zero_frac):.3f}，"
    f"范围 {zero_frac.min():.3f}–{zero_frac.max():.3f}"
)

# 5. 与旧版排序库比较
old_dir = params.get("compare_with")
if old_dir:
    old_prefix = Path(old_dir) / params["db_prefix"]
    old_rank = pf.read_feather(
        f"{old_prefix}.genes_vs_motifs.rankings.feather"
    ).set_index("motifs")
    old_score = pf.read_feather(
        f"{old_prefix}.genes_vs_motifs.scores.feather"
    ).set_index("motifs")
    common = sorted(set(old_rank.index) & set(ranks.index))
    report.append(
        f"旧版排序库：{old_rank.shape[0]} motif × {old_rank.shape[1]} 基因；基因集合相同：{set(old_rank.columns) == set(ranks.columns)}"
    )
    report.append(
        f"共有 motif：{len(common)}；只在新版 {len(set(ranks.index) - set(old_rank.index))}；只在旧版 {len(set(old_rank.index) - set(ranks.index))}"
    )
    if common and set(old_rank.columns) == set(ranks.columns):
        cols = list(ranks.columns)
        d = np.abs(
            old_score.loc[common, cols].to_numpy() - scores.loc[common, cols].to_numpy()
        )
        same_rank = (
            old_rank.loc[common, cols].to_numpy() == ranks.loc[common, cols].to_numpy()
        ).all(axis=1)
        report.append(
            f"共有 motif 的 CRM 分数最大差：{d.max():.3g}（0 = 完全相同；64 线程不改变打分）"
        )
        report.append(
            f"共有 motif 排名完全相同：{same_rank.sum()}/{len(common)}（不同只可能来自同分基因的随机打破顺序）"
        )
        if d.max() > 1e-6:
            failures.append("共有 motif 的分数与旧版不同")

# 6. 表达矩阵基因 ID
loom = params.get("expression_check_loom")
if loom and Path(loom).is_file():
    import h5py
    import re

    with h5py.File(loom, "r") as f:
        g = [
            x.decode() if isinstance(x, bytes) else str(x)
            for x in f["row_attrs"]["Gene"][:]
        ]
    pat = re.compile(r"^LOC-Os\d{2}g\d{5}$")
    inter = set(g) & set(fasta_genes)
    report.append(
        f"表达矩阵（{Path(loom).name}）基因 {len(g)}：LOC-Os 格式 {sum(bool(pat.match(x)) for x in g)}；"
        f"LOC_Os 格式 {sum(x.startswith('LOC_Os') for x in g)}；在排序库中 {len(inter)}；不在 {len(set(g) - inter)}"
    )

report.insert(0, "验证结果：" + ("通过" if not failures else "未通过"))
report += [f"失败：{f}" for f in failures]
(step_out / "validation_report.txt").write_text(
    "\n".join(report) + "\n", encoding="utf-8"
)
print("\n".join(report))
if failures:
    sys.exit(1)
