#!/usr/bin/env python3
"""04-2：独立验证 GRN 结果（只读）。在 pySCENIC 0.12.1 容器里运行。

输入：outputs.grn/run_*/adjacencies.tsv、inputs.grn_loom、inputs.grn_tf_list、（可选）inputs.old_grn_adjacencies
输出：outputs.grn_validation/validation_report.txt、importance_quantiles.tsv、run_overlap.tsv

每次运行检查：表头；TF ⊂ TF 列表；target ⊂ loom 基因；无自环；无重复边；importance 有限且 > 0；
             覆盖：有边的 TF 数 / target 数（没边的 target 列出数量）；importance 分位数；每个 target 的边数分布。
运行间（以 run_00 为参照）：边集合 Jaccard；importance Spearman（并集，缺失记 0）；
             每个 target 的 top-50 TF 重合率（ctx 的 top50 模块就是这么取的）；全局 top-1% 边 Jaccard。
旧结果对照（若给出）：基因 ID 交集、边重合、共同边 importance Spearman（只作参考，输入已变）。
"""
import sys, glob
from pathlib import Path
import argparse, yaml
import numpy as np, pandas as pd, loompy
from scipy.stats import spearmanr

ap = argparse.ArgumentParser(); ap.add_argument("--config", required=True, type=Path)
cfg = yaml.safe_load(ap.parse_args().config.open(encoding="utf-8"))
P = cfg["parameters"]["grn"]
gd = Path(cfg["outputs"]["grn"]); vd = Path(cfg["outputs"]["grn_validation"])
if vd.exists(): sys.exit(f"验证目录已存在：{vd}")
vd.mkdir(parents=True)
with loompy.connect(cfg["inputs"]["grn_loom"], mode="r", validate=False) as ds:
    genes = [str(g) for g in ds.ra["Gene"]]
tfs = [l.strip() for l in open(cfg["inputs"]["grn_tf_list"]) if l.strip()]
gidx = {g: i for i, g in enumerate(genes)}; G = len(genes)
rep, fail = [], []
def check(ok, msg):
    if not ok: fail.append(msg)

runs = sorted(Path(p).parent for p in glob.glob(str(gd / "run_*" / "adjacencies.tsv")))
expected = {P["run_tag"]} if P.get("run_tag") else {f"run_{i:02d}_seed{int(sd)}" for i, sd in enumerate(P["seeds"])}
unexpected = [r.name for r in runs if r.name not in expected]
check(not unexpected, f"有不属于 seeds 的运行目录：{unexpected}")
check(len(runs) > 0, "没有找到任何运行")
leftover = glob.glob(str(gd / "run_*" / "adjacencies.tmp.tsv"))
check(not leftover, f"有未完成的临时文件：{leftover}")
rep.append(f"loom 基因 {G}；TF 列表 {len(tfs)}；已完成运行 {len(runs)}/{len(P['seeds'])}：{[r.name for r in runs]}"
           + ("（其余种子尚未运行，这是计划内的）" if len(runs) < len(P["seeds"]) else ""))
TOPK = int(P.get("validate_top_per_target", 50))

def load(p):
    d = pd.read_csv(p, sep="\t", dtype={"TF": "category", "target": "category", "importance": "float64"})
    return d
quant, keys = [], {}
for r in runs:
    d = load(r / "adjacencies.tsv"); name = r.name
    check(list(d.columns) == ["TF", "target", "importance"], f"{name} 表头 {list(d.columns)}")
    tfset, gset = set(tfs), set(genes)
    bad_tf = set(d.TF.cat.categories) - tfset; bad_tg = set(d.target.cat.categories) - gset
    check(not bad_tf, f"{name}: {len(bad_tf)} 个 TF 不在列表"); check(not bad_tg, f"{name}: {len(bad_tg)} 个 target 不在 loom")
    selfl = int((d.TF.astype(str) == d.target.astype(str)).sum()); check(selfl == 0, f"{name}: 自环 {selfl}")
    ti = d.TF.map(gidx).astype("int64").values; gi = d.target.map(gidx).astype("int64").values
    key = ti * G + gi
    dup = len(key) - len(np.unique(key)); check(dup == 0, f"{name}: 重复边 {dup}")
    imp = d.importance.values
    check(np.isfinite(imp).all(), f"{name}: importance 有 NaN/Inf"); check((imp > 0).all(), f"{name}: importance ≤ 0")
    ntf = d.TF.nunique(); ntg = d.target.nunique()
    per_t = d.groupby("target", observed=True).size()
    q = np.quantile(imp, [0, .01, .25, .5, .75, .9, .99, .999, 1])
    quant.append([name, len(d), ntf, ntg] + list(q))
    rep.append(f"{name}: 边 {len(d):,}；有边 TF {ntf}/{len(tfs)}；有边 target {ntg}/{G}（无边 {G-ntg}）；"
               f"每 target 边数 中位 {int(per_t.median())} 范围 {per_t.min()}–{per_t.max()}；"
               f"importance 中位 {q[3]:.3g}，99% {q[6]:.3g}，最大 {q[8]:.3g}")
    s = pd.Series(imp, index=key)
    # 每个 target 的 top-K TF
    top = d.sort_values(["target", "importance"], ascending=[True, False]).groupby("target", observed=True).head(TOPK)
    keys[name] = (s, set((top.TF.map(gidx).astype("int64") * G + top.target.map(gidx).astype("int64")).values))
    del d
pd.DataFrame(quant, columns=["run", "n_edges", "n_TF", "n_target", "q0", "q01", "q25", "q50", "q75", "q90", "q99", "q999", "q100"]
             ).to_csv(vd / "importance_quantiles.tsv", sep="\t", index=False)

ov = []
if len(runs) > 1:
    ref = runs[0].name; s0, t0 = keys[ref]
    for r in runs[1:]:
        s1, t1 = keys[r.name]
        u = s0.index.union(s1.index)
        x = s0.reindex(u).fillna(0).values; y = s1.reindex(u).fillna(0).values
        rho = spearmanr(x, y).correlation
        n = max(1, int(0.01 * len(u)))
        a = set(u[np.argsort(-x)[:n]]); b = set(u[np.argsort(-y)[:n]])
        row = [ref, r.name, len(s0.index.intersection(s1.index)) / len(u), rho, len(a & b) / len(a | b),
               len(t0 & t1) / len(t0 | t1)]
        ov.append(row)
        rep.append(f"{ref} vs {r.name}: 边集 Jaccard {row[2]:.3f}；Spearman {rho:.3f}；全局 top1% Jaccard {row[4]:.3f}；"
                   f"每 target top{TOPK} 边 Jaccard {row[5]:.3f}")
    pd.DataFrame(ov, columns=["ref", "run", "edge_jaccard", "spearman_union", "top1pct_jaccard", f"top{TOPK}_per_target_jaccard"]
                 ).to_csv(vd / "run_overlap.tsv", sep="\t", index=False)

old = cfg["inputs"].get("old_grn_adjacencies")
if old and Path(old).exists():
    o = pd.read_csv(old, sep="\t")
    og = set(o.TF) | set(o.target); share = og & set(genes)
    rep.append(f"旧 GRN：{len(o):,} 边；{o.TF.nunique()} TF，{o.target.nunique()} target；与新 loom 共同基因 {len(share)}（旧 {len(og)}）")
    o = o[o.TF.isin(gidx) & o.target.isin(gidx)]
    ok_ = o.TF.map(gidx).values * G + o.target.map(gidx).values
    so = pd.Series(o.importance.values, index=ok_)
    s0 = keys[runs[0].name][0]; com = so.index.intersection(s0.index)
    rho = spearmanr(so.reindex(com).values, s0.reindex(com).values).correlation if len(com) > 2 else float("nan")
    # 只在"两边都可能出现"的边空间里比：TF ∈ 新旧两个 TF 列表，target ∈ 新旧共同基因
    old_tfs = set(o.TF); shared_tf = old_tfs & set(tfs); shared_g = set(o.target) & set(genes)
    rep.append(f"新旧共同 TF {len(shared_tf)}（旧 {len(old_tfs)}，新 {len(tfs)}）；共同 target 基因 {len(shared_g)}")
    tf_ok = np.isin(so.index // G, [gidx[t] for t in shared_tf]); tg_ok = np.isin(so.index % G, [gidx[g] for g in shared_g])
    so_r = so[tf_ok & tg_ok]
    tf_ok = np.isin(s0.index // G, [gidx[t] for t in shared_tf]); tg_ok = np.isin(s0.index % G, [gidx[g] for g in shared_g])
    s0_r = s0[tf_ok & tg_ok]
    rep.append(f"共同边空间内：旧 {len(so_r):,} 条边，新 {len(s0_r):,} 条边")
    for N in (1_000, 10_000, 100_000, 1_000_000):
        if N > min(len(so_r), len(s0_r)):
            continue                                  # N 超过任一边集大小时比例没有意义
        a_ = set(so_r.nlargest(N).index); b_ = set(s0_r.nlargest(N).index)
        rep.append(f"  共同边空间内 top {N:,} 边重合：{len(a_ & b_)/N:.3f}（随机期望约 {N/len(s0_r):.4f}）")
    rep.append(f"旧 vs {runs[0].name}（只看两边都可能出现的基因）：共同边 {len(com):,}，占旧 {len(com)/len(so):.3f}、占新 {len(com)/len(s0):.3f}；"
               f"共同边 importance Spearman {rho:.3f}（输入、TF 列表、metacell 都变了，只作参考）")

txt = "04 GRN 验证报告\n" + "\n".join(rep) + "\n\n" + ("全部通过\n" if not fail else "失败：\n" + "\n".join(fail) + "\n")
(vd / "validation_report.txt").write_text(txt, encoding="utf-8"); print(txt)
sys.exit(1 if fail else 0)
