"""62A。分别计算全局、器官、器官内细胞类型的 TF 与靶基因表达统计。
每次只做一个范围。用法  62a_expression.py global|organ|cell_type rice。先看 robust.tsv。
"""
import gzip
import re
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

if (len(sys.argv) != 3 or sys.argv[1] not in ("global", "organ", "cell_type")
        or not re.fullmatch("[A-Za-z0-9][A-Za-z0-9_-]*", sys.argv[2])):
    sys.exit(__doc__)
scope, run = sys.argv[1:]
root = Path("09_candidate_prioritization/v2")
out = root / "step62_expression_support" / scope / run
if out.parent.is_symlink() or out.is_symlink() or out.exists():
    sys.exit(f"{out} 已存在或指向链接，请直接复检或换新名称。")


def require(ok, name):
    if not ok:
        sys.exit("请检查 " + name)


# 以第 61 步 TF、target 联合主键为全集。第 43 步只用于复核全局口径。
ids = ["TF", "target"]
needed = ids + ["review_order", "priority", "regulon", "stability_flag"]
edges = pd.read_table(root/"step61_ranking/ranking"/run/"ranked_edges.tsv", usecols=needed, keep_default_na=False)
edges = edges.sort_values("review_order").reset_index(drop=True)
focus = pd.read_table(root/"step61_ranking/ranking"/run/"robust.tsv", usecols=ids, keep_default_na=False)
core = edges.stability_flag.eq("ALL_96")
require(len(edges) == 19424 and not edges.duplicated(ids).any() and (edges.TF != edges.target).all()
        and (edges.regulon == edges.TF+"(+)").all() and edges.TF.nunique() == 140
        and np.array_equal(edges.review_order, np.arange(1, 19425)), "候选主键或顺序")
require(len(focus) == core.sum() == 187 and not focus.duplicated(ids).any()
        and set(zip(focus.TF, focus.target)) == set(zip(edges.TF[core], edges.target[core]))
        and (edges.priority.str[:2].eq("01") == core).all(), "第 61 步 96/96 名单")
keys = edges[["review_order", "priority", "TF", "target"]]

# 只按 Gene、CellID 对齐，不按上游的文件行序假定对应关系。
genes = pd.Index(pd.unique(pd.concat([edges.TF, edges.target])))
left, right = genes.get_indexer(edges.TF), genes.get_indexer(edges.target)
meta = pd.read_table("03_expression/metacells/rice/metacells.tsv", keep_default_na=False)
meta = meta.set_index("metacell_id", verify_integrity=True)
with h5py.File("03_expression/loom/rice/expression.loom", "r") as h:
    gids = pd.Index(h["row_attrs/Gene"].asstr()[:])
    cells = pd.Index(h["col_attrs/CellID"].asstr()[:])
    data = h["matrix"]
    require(gids.is_unique and cells.is_unique and set(meta.index) == set(cells)
            and data.shape == (len(gids), len(cells)) and genes.isin(gids).all(), "Loom 基因或 metacell 编号")
    x = data[:][gids.get_indexer(genes)].astype(np.float64, copy=False)
meta = meta.loc[cells].reset_index()
require(np.isfinite(x).all() and x.min() >= 0 and len(meta) == 3522 and meta.n_cells.sum() == 115395,
        "表达矩阵、细胞数量")
require(meta.organ.nunique() == 8 and meta["sample"].nunique() == 16
        and (meta["sample"] == meta.organ+"_"+meta.replicate).all(), "样本 ID")
coverage = meta.groupby(["organ", "cell_type", "replicate"]).size().unstack()
require(coverage.shape == (56, 2) and coverage.notna().all().all()
        and set(coverage.columns) == {"Rep1", "Rep2"}, "器官及细胞类型的两份样本")


# 分块计算行向量内积。每个基因只计算一次均值和并列平均秩。
def dot(a, b):
    return np.einsum("ij,ij->i", a, b)


def products(z):
    return np.concatenate([dot(z[left[i:i+512]], z[right[i:i+512]]) for i in range(0, len(edges), 512)])


def corr(centered):
    norm = np.sqrt(dot(centered, centered))
    denom = norm[left] * norm[right]
    value = np.divide(products(centered), denom, out=np.full(len(edges), np.nan), where=denom > 0)
    return np.clip(value, -1, 1)


def joint(z):
    return products((z > 0).astype(np.int32))


def measure(z):
    n = z.shape[1]
    detected = np.count_nonzero(z, axis=1)
    avg = z.mean(axis=1)
    fixed = np.ptp(z, axis=1) == 0
    const = fixed[left] | fixed[right]
    p = corr(z - avg[:, None])
    ranks = pd.DataFrame(z).rank(axis=1, method="average").to_numpy()
    rho = corr(ranks - (n + 1) / 2)
    # 保留第 44 步可算的原值。仅允许 OK 行进入两份样本的方向判定。
    p[const | (n < 3)] = rho[const | (n < 3)] = np.nan
    t, y = detected[left], detected[right]
    state = np.select([np.full(len(edges), n < 10), const, np.minimum(t, y) < 3],
                      ["FEW_MC", "CONSTANT", "SPARSE"], default="OK")
    together = joint(z)
    return pd.DataFrame(dict(n_mc=n, tf_n=t, target_n=y, joint_n=together, tf_pct=100*t/n,
                             target_pct=100*y/n, joint_pct=100*together/n, mean_tf=avg[left],
                             mean_target=avg[right], pearson=p, spearman=rho, status=state))


def adjusted(by):
    # 对每个基因减去分层均值后，再跨全部 metacell 计算 Pearson。
    z = x.copy()
    for ix in meta.groupby(by).indices.values():
        part = x[:, ix]
        z[:, ix] = part - part.mean(axis=1, keepdims=True)
    return corr(z)


def overall():
    s = measure(x)
    raw = pd.read_table("06_downstream/correlations/rice/correlations.tsv")
    check = raw[raw.is_self == 0].set_index(ids, verify_integrity=True)
    require(len(check) == len(edges), "第 43 步非自身关系数")
    check = check.loc[pd.MultiIndex.from_frame(edges[ids])]
    for a, b in zip(["tf_n", "target_n", "mean_tf", "mean_target", "pearson", "spearman"],
                    ["tf_detected", "target_detected", "mean_tf", "mean_target", "pearson", "spearman"]):
        require(np.allclose(s[a], check[b], atol=1e-10, rtol=1e-9, equal_nan=True), "第 43 步 " + b)
    s["constant_activity"] = check.constant_activity.to_numpy().astype(int)
    s["within_organ_r"] = adjusted("organ")
    s["within_sample_r"] = adjusted("sample")
    s["within_sample_type_r"] = adjusted(["sample", "cell_type"])
    return pd.concat([keys, s], axis=1)


def background(sample):
    # 同一器官同一份样本。等权对照只改变其他类型的权重。
    part = meta[meta["sample"] == sample]
    raw = x[:, part.index]
    types = part.groupby("cell_type").groups
    pct_sum = sum(100*joint(x[:, ix])/len(ix) for ix in types.values())
    return len(part), raw.sum(axis=1), joint(raw), len(types), pct_sum


def contrasts(s, bg):
    n, total, both, k, pct_sum = bg
    rest = n - int(s.n_mc.iloc[0])
    s["other_mc"] = rest
    if rest == 0:
        s[["delta_tf", "delta_target", "delta_joint_pp", "equal_joint_pp"]] = np.nan
        return
    for label, ix in [("tf", left), ("target", right)]:
        avg = s["mean_"+label]
        s["delta_"+label] = avg - (total[ix] - avg*s.n_mc)/rest
    s["delta_joint_pp"] = s.joint_pct - 100*(both - s.joint_n)/rest
    s["equal_joint_pp"] = s.joint_pct - (pct_sum - s.joint_pct)/(k-1)


def grouped():
    by_type = scope == "cell_type"
    groups = ["organ", "cell_type"] if by_type else "organ"
    bg = {name: background(name) for name in meta["sample"].unique()} if by_type else {}
    for group, frame in meta.groupby(groups, sort=True):
        organ, cell = group if by_type else (group, "ALL")
        info = keys.assign(organ=organ, cell_type=cell)
        parts = [info, measure(x[:, frame.index])]
        for rep in ("Rep1", "Rep2"):
            sub = frame[frame.replicate == rep]
            s = measure(x[:, sub.index])
            if by_type:
                contrasts(s, bg[organ+"_"+rep])
            parts.append(s.add_prefix(rep+"_"))
        yield pd.concat(parts, axis=1)


# 每次只生成一个范围。按组写全量压缩表，另存 187 条关系的所有相关行。
out.mkdir(parents=True)
blocks = [overall()] if scope == "global" else grouped()
count = 0
with gzip.open(out/"all.tsv.gz", "xt", encoding="utf-8", compresslevel=3) as f, \
        (out/"robust.tsv").open("x", encoding="utf-8") as g:
    for block in blocks:
        for table, handle in [(block, f), (block.loc[core], g)]:
            table.to_csv(handle, sep="\t", header=count == 0, index=False, na_rep="NA", float_format="%.12g")
        count += 1
require(count == {"global": 1, "organ": 8, "cell_type": 56}[scope], "分组数")
print("DONE 62A", scope, "all", len(edges)*count, "robust", int(core.sum())*count, out)
