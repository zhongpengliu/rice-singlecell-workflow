#!/usr/bin/env python3
"""03-2：独立验证 03 的表达矩阵（只读，不改任何文件）。在 pySCENIC 0.12.1 容器里运行。

输入（config.yaml）：outputs.expression、inputs.rankings、inputs.grn_tf_candidates、inputs.motif_supported_tfs、
                    parameters.expression（expected_cells、expected_groups、min_size、scale_factor、normalization、基因过滤阈值）
输出（config.yaml）：outputs.expression_validation/validation_report.txt

检查：
1. loom 能用 loompy 打开，也能用 pySCENIC 自己的读取函数 load_exp_matrix 读入；行属性 Gene、列属性 CellID 存在且唯一；
2. 矩阵没有 NaN / Inf / 负值；
3. 基因 ⊂ 排序库基因（ctxcore 读取）；GRN TF 列表 ⊂ loom 基因，= 候选 TF ∩ loom 基因；报告与 1,892 / 804 的重合；
4. 成员表：每个细胞恰好出现一次，总数 = expected_cells；每个 metacell 的细胞数 = 成员表计数；
5. 没有 metacell 跨器官 / 细胞类型 / 重复（成员表中每个 metacell 只对应一种组合，且与元数据一致）；
6. 器官 × 细胞类型组数 = expected_groups；metacell 大小分布；少于 min_size 的 metacell 只允许出现在整个子组都不足 min_size 时；
7. 基因过滤：loom 基因 = 04_gene_filter.tsv 中 keep 的基因；按 frac 列复算规则一致；
8. 标准化一致：expm1(x) × total_UMI / scale 应为整数（= 原始求和 counts）；每列合计 × total_UMI / scale = UMI_in_kept_genes。
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config_utils import load_config, new_output_dir

import numpy as np
import pandas as pd
import loompy
from ctxcore.rnkdb import FeatherRankingDatabase

cfg = load_config()
P = cfg["parameters"]["expression"]
d = Path(cfg["outputs"]["expression"])
loom_file = d / "05_expression_for_scenic.loom"
fail, rep = [], []
def check(ok, msg):
    if not ok:
        fail.append(msg)

# 1. 读取
with loompy.connect(str(loom_file), mode="r", validate=False) as ds:
    ra, ca = list(ds.ra.keys()), list(ds.ca.keys())
    genes = [str(g) for g in ds.ra["Gene"]]
    cells = [str(c) for c in ds.ca["CellID"]]
    X = np.asarray(ds[:, :], dtype=np.float64)
    dtype = ds[0:1, 0:1].dtype
rep.append(f"loom：{len(genes)} 基因 × {len(cells)} metacell；数据类型 {dtype}；行属性 {ra}；列属性 {ca}")
check(len(set(genes)) == len(genes), "Gene 有重复")
check(len(set(cells)) == len(cells), "CellID 有重复")
try:
    from pyscenic.cli.utils import load_exp_matrix
    ex = load_exp_matrix(str(loom_file))                     # pySCENIC grn / ctx / aucell 读 loom 的函数
    ok = ex.shape == (len(cells), len(genes)) and list(ex.columns) == genes and list(ex.index) == cells
    rep.append(f"pySCENIC load_exp_matrix：形状 {ex.shape}（细胞 × 基因），与 loompy 一致：{ok}")
    check(ok, "pySCENIC load_exp_matrix 读入结果与 loompy 不一致")
    del ex
except Exception as e:                                       # 读不了就是失败
    fail.append(f"pySCENIC load_exp_matrix 读取失败：{e!r}")

# 2. 数值
check(np.isfinite(X).all(), "矩阵有 NaN 或 Inf")
check((X >= 0).all(), "矩阵有负值")

# 3. 基因与 TF
db = FeatherRankingDatabase(cfg["inputs"]["rankings"], name="rankings")
db_genes = set(db.genes)
miss = [g for g in genes if g not in db_genes]
rep.append(f"基因在排序库中：{len(genes) - len(miss)}/{len(genes)}（排序库 {len(db_genes)}）")
check(not miss, f"{len(miss)} 个基因不在排序库中，例如 {miss[:5]}")
read = lambda p: [l.strip() for l in Path(p).read_text().splitlines() if l.strip()]
tfs = read(d / "06_grn_TF_list.txt")
cand, motif = set(read(cfg["inputs"]["grn_tf_candidates"])), set(read(cfg["inputs"]["motif_supported_tfs"]))
gset = set(genes)
check(set(tfs) <= gset, "TF 列表中有不在 loom 里的基因")
check(set(tfs) == cand & gset, "TF 列表 ≠ 候选 TF ∩ loom 基因")
rep.append(f"GRN TF：{len(tfs)}；候选 TF {len(cand)} 中在 loom {len(cand & gset)}；有 motif 的 TF {len(motif)} 中在 loom {len(motif & gset)}")

# 4. 成员表
meta = pd.read_csv(d / "02_metacell_metadata.tsv", sep="\t", keep_default_na=False)
memb = pd.read_csv(d / "03_cell_to_metacell.tsv", sep="\t", keep_default_na=False)
check(list(meta["metacell_id"]) == cells, "元数据顺序与 loom 列不一致")
dup = int(memb["cell"].duplicated().sum())
check(dup == 0, f"{dup} 个细胞出现多次")
exp_cells = int(P["expected_cells"])
rep.append(f"细胞：{len(memb)}（预期 {exp_cells}），重复出现 {dup}，未分配 0（成员表只含已分配细胞，总数核对）")
check(len(memb) == exp_cells, "细胞总数与预期不符")
check(set(memb["metacell_id"]) == set(cells), "成员表的 metacell 与 loom 不一致")
cnt = memb.groupby("metacell_id").size().reindex(meta["metacell_id"])
check((cnt.to_numpy() == meta["n_cells"].to_numpy()).all(), "metacell 细胞数与成员表不一致")

# 5. 不跨组
combo = memb.groupby("metacell_id")[["organ", "cell_type", "replicate"]].nunique()
cross = int((combo.max(axis=1) > 1).sum())
rep.append(f"跨器官 / 细胞类型 / 重复的 metacell：{cross}")
check(cross == 0, f"{cross} 个 metacell 跨器官、细胞类型或重复")
first = memb.drop_duplicates("metacell_id").set_index("metacell_id")[["organ", "cell_type", "replicate"]]
m2 = meta.set_index("metacell_id")[["organ", "cell_type", "replicate"]]
check(first.reindex(m2.index).astype(str).equals(m2.astype(str)), "元数据的器官 / 细胞类型 / 重复与成员表不一致")
prefix_ok = all(c.startswith(f"{o}__{t}__{r}__MC") for c, o, t, r in
                zip(meta["metacell_id"], meta["organ"], meta["cell_type"], meta["replicate"]))
check(prefix_ok, "metacell 名称与器官 / 细胞类型 / 重复不符")

# 6. 组与大小
meta["group"] = meta["organ"] + "__" + meta["cell_type"]
per = meta.groupby("group").size()
rep.append(f"器官 × 细胞类型组：{len(per)}（预期 {P['expected_groups']}）；每组 metacell 数最少 {per.min()}（{per.idxmin()}），最多 {per.max()}（{per.idxmax()}）")
check(len(per) == int(P["expected_groups"]), "器官 × 细胞类型组数与预期不符")
sub_n = memb.groupby(["organ", "cell_type", "replicate"]).size()
rep.append(f"子组（× 重复）：{len(sub_n)}；每个子组 metacell 数最少 {meta.groupby(['organ','cell_type','replicate']).size().min()}")
q = np.quantile(meta["n_cells"], [0, .01, .05, .25, .5, .75, .95, .99, 1])
rep.append("metacell 细胞数分位（0/1/5/25/50/75/95/99/100%）：" + " / ".join(f"{x:g}" for x in q))
small = meta[meta["n_cells"] < int(P["min_size"])]
if len(small):
    bad = [m for m, o, t, r in zip(small["metacell_id"], small["organ"], small["cell_type"], small["replicate"])
           if sub_n[(o, t, r)] >= int(P["min_size"])]
    check(not bad, f"{len(bad)} 个 metacell 小于 min_size，但所在子组细胞数足够")
rep.append(f"小于 min_size（{P['min_size']}）的 metacell：{len(small)}")
rep.append(f"unknown 细胞类型的 metacell：{int(meta['is_unknown_cell_type'].astype(str).str.upper().eq('TRUE').sum())}")

# 7. 基因过滤
gf = pd.read_csv(d / "04_gene_filter.tsv", sep="\t", keep_default_na=False)
as_bool = lambda s: s.astype(str).str.upper().eq("TRUE")
kept = list(gf.loc[as_bool(gf["keep"]), "gene"])
check(kept == genes, "loom 基因与 04_gene_filter.tsv 的 keep 不一致（集合或顺序）")
rule = as_bool(gf["in_rankings"]) & ((gf["frac_metacells"] >= float(P["gene_min_frac_global"]) - 1e-6) |
                                     (gf["max_frac_in_group"] >= float(P["gene_min_frac_in_group"]) - 1e-6))
check((rule == as_bool(gf["keep"])).all(), "按阈值复算的保留基因与 keep 列不一致")
rep.append(f"基因过滤：{len(gf)} → {len(kept)}（全局规则 {int(as_bool(gf['pass_global']).sum())}，"
           f"只靠组内规则 {int((as_bool(gf['keep']) & ~as_bool(gf['pass_global'])).sum())}）")

# 8. 标准化
sf = float(P["scale_factor"])
lib = meta["total_UMI"].to_numpy(dtype=float)
if P["normalization"] == "log1p_cp10k":
    raw = np.expm1(X) * lib[None, :] / sf
elif P["normalization"] == "cp10k":
    raw = X * lib[None, :] / sf
else:
    raw = X
err = np.abs(raw - np.rint(raw))
tol = np.maximum(1e-3, 1e-5 * raw)
n_bad = int((err > tol).sum())
rep.append(f"还原 counts 的整数误差：最大 {err.max():.2e}；超出容差的格子 {n_bad}")
check(n_bad == 0, "标准化值还原不成整数 counts")
colsum = np.rint(raw).sum(axis=0)
check(np.allclose(colsum, meta["UMI_in_kept_genes"].to_numpy(dtype=float), rtol=1e-6, atol=0.5),
      "还原 counts 的列合计 ≠ UMI_in_kept_genes")
check((colsum <= lib + 0.5).all(), "保留基因 counts 超过总 counts")
frac = colsum / lib
rep.append(f"保留基因占 counts 比例：中位 {np.median(frac):.4f}，最小 {frac.min():.4f}")

out = new_output_dir(cfg["outputs"]["expression_validation"])
rep.insert(0, "验证结果：" + ("通过" if not fail else "未通过"))
rep += [f"失败：{f}" for f in fail]
(out / "validation_report.txt").write_text("\n".join(rep) + "\n", encoding="utf-8")
print("\n".join(rep))
sys.exit(1 if fail else 0)
