"""独立复检正式 ctx 表。只读网络、表达、正式数据库和结果，不运行 ctx 或加载修正副本。"""
import argparse
import csv
import math
import os
from ast import literal_eval
from importlib.metadata import version
from pathlib import Path

for name in ("OMP", "OPENBLAS", "MKL", "NUMBA", "NUMEXPR"):
    os.environ[name + "_NUM_THREADS"] = "1"

import numpy as np
import pandas as pd
from pyscenic.cli.utils import load_adjacencies, load_exp_matrix
from pyscenic.utils import modules_from_adjacencies

LIB = Path(__file__).resolve().parents[2] / "02_database/cistarget_filtered"
RANKS = LIB / "MSU7_TSS_up2000_down500.variable.genes_vs_motifs.rankings.feather"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def modules(edges, expression):
    # 仅复用原版的读入和候选模块构造。后面的富集、峰值和靶基因均独立计算。
    require(edges.suffix in (".tsv", ".csv") and expression.suffix in (".csv", ".tsv", ".loom"),
            "请使用原始的候选边表和表达矩阵。")
    network = load_adjacencies(str(edges))
    require(list(network) == ["TF", "target", "importance"] and not network.empty, "候选网络格式不符。")
    require(not network.duplicated(["TF", "target"]).any(), "候选边重复。")
    require(np.isfinite(network.importance).all() and (network.importance >= 0).all(), "候选权重异常。")
    if expression.suffix != ".loom":
        with expression.open() as f:
            fields = next(csv.reader(f, delimiter="\t" if expression.suffix == ".tsv" else ","), [])[1:]
        require(fields and all(g.strip() for g in fields) and len(set(fields)) == len(fields),
                "表达矩阵原始列名为空或重复。")
    expr = load_exp_matrix(str(expression))
    require(expr.index.is_unique and expr.columns.is_unique, "重复的细胞或基因编号。")
    names = set(network.TF) | set(network.target)
    require(names <= set(expr.columns), "候选网络中存在表达矩阵没有的基因，请核对输入方向与编号。")
    return modules_from_adjacencies(network, expr, min_genes=20)


def annotations(table, ranks):
    path = "motif_annotations.tbl" if table == "main" else "motif_annotations_experimental.tbl"
    pairs = {}
    with (LIB / path).open() as f:
        rows = csv.reader(f, delimiter="\t")
        require(next(rows) == ["#motif_id", "gene_name", "motif_similarity_qvalue",
                               "orthologous_identity", "description"], "注释表表头不符。")
        for motif, tf, q, identity, desc in rows:
            require((tf, motif) not in pairs and motif in ranks.index and tf in ranks.columns
                    and float(q) == 0 and float(identity) == 1 and desc, f"正式注释异常 {tf} {motif}")
            pairs[tf, motif] = desc
    require(len(pairs) == (9866 if table == "main" else 55), "请复检第 23 步的正式注释表。")
    return pairs


def read_result(path):
    # 模块上下文是键的一部分。同一 TF–motif 可以合法地出现在多个模块。
    result = {}
    csv.field_size_limit(16 * 1024 * 1024)
    with path.open() as f:
        rows = csv.reader(f, delimiter="\t")
        fields = "AUC NES MotifSimilarityQvalue OrthologousIdentity Annotation Context TargetGenes RankAtMax"
        require(next(rows) == ["", ""] + ["Enrichment"] * 8
                and next(rows) == ["", ""] + fields.split()
                and next(rows) == ["TF", "MotifID"] + [""] * 8, "ctx 三行表头不符。")
        for tf, motif, auc, nes, q, identity, desc, context, genes, peak in rows:
            require(context.startswith("frozenset(") and context.endswith(")"), "Context 格式错误。")
            labels = literal_eval(context[10:-1])
            require(isinstance(labels, set) and RANKS.stem in labels, "ctx 所用排名库不符。")
            key = (tf, motif, frozenset(labels - {RANKS.stem}))
            require(key not in result, f"重复的 TF、motif 和模块 {key}")
            require(float(q) == 0 and float(identity) == 1, f"注释兼容值不符 {key}")
            result[key] = (float(auc), float(nes), desc, int(peak), genes)
    require(result, "结果没有富集行。")
    return result


def expected(module, ranks, matrix, pairs):
    # 与原版一致，缺失基因比例达到 20% 时整个模块跳过。
    tf = module.transcription_factor
    genes = np.array([g for g in module.genes if g in ranks.columns])
    if (len(module) - len(genes)) / len(module) >= 0.20:
        return
    selected = matrix[:, ranks.columns.get_indexer(genes)]
    # AUC 使用无权重计数。排名从 0 开始，按 ctxcore 0.2.0 的积分终点减一。
    limit = round(0.05 * ranks.shape[1])
    auc = np.maximum(limit - 1 - selected, 0).sum(axis=1) / (limit * len(genes))
    sd = auc.std()
    if sd == 0:
        return
    nes = (auc - auc.mean()) / sd
    hits = [i for i in np.flatnonzero(nes >= 3.0) if (tf, ranks.index[i]) in pairs]
    if not hits:
        return

    # 按库内的 motif 行号构造前 5,000 名的累计命中曲线，完全不使用注释排序位置。
    curves = np.zeros((len(ranks), 5000))
    rows, cols = np.nonzero(selected < 5000)
    np.add.at(curves, (rows, selected[rows, cols]), 1)
    curves.cumsum(axis=1, out=curves)
    baseline = curves.mean(axis=0) + 2 * curves.std(axis=0)
    for i in hits:
        motif = ranks.index[i]
        peak = int(np.argmax(curves[i] - baseline))
        # 输出靶基因的权重仍取自原始模块，不能把候选边全部改成 1。
        targets = [(genes[j], module[genes[j]]) for j in np.argsort(selected[i]) if selected[i, j] <= peak]
        yield (tf, motif, module.context), (auc[i], nes[i], pairs[tf, motif], peak, targets)


def check(args):
    require(version("pyscenic") == "0.12.1" and version("ctxcore") == "0.2.0", "请使用项目锁定的环境。")
    path = args.outdir / f"ctx_{args.table}.tsv"
    result = read_result(path)
    total = len(result)
    candidates = modules(args.edges, args.expression)
    ranks = pd.read_feather(RANKS, use_threads=False).set_index("motifs")
    require(ranks.shape == (1330, 55986) and ranks.index.is_unique and ranks.columns.is_unique,
            "正式排名库维度或编号不符。")
    matrix = ranks.to_numpy()
    pairs = annotations(args.table, ranks)
    failures = []
    for module in candidates:
        for key, (auc, nes, desc, peak, targets) in expected(module, ranks, matrix, pairs):
            require(key in result, f"缺少应有的富集行 {key}")
            a, n, d, k, t = result.pop(key)
            require(d == desc and math.isclose(a, auc) and math.isclose(n, nes), f"注释或分数不符 {key}")
            if k != peak or literal_eval(t) != targets:
                failures.append(f"{key} RankAtMax={k}，预期 {peak}")
    if result:
        raise ValueError(f"有 {len(result)} 行不应出现，例如 {next(iter(result))}")
    if failures:
        raise ValueError(f"{len(failures)}/{total} 行的峰值、靶基因顺序或权重不符。首例 {failures[0]}")
    print(f"PASS  ctx  {args.table}  {len(candidates)} 个候选模块，{total} 行的注释、分数、峰值及靶基因一致。")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("edges", type=Path, help="生成时的候选网络")
    parser.add_argument("expression", type=Path, help="生成时的表达矩阵")
    parser.add_argument("table", choices=["main", "experimental"])
    parser.add_argument("outdir", type=Path, help="已有 ctx 结果目录，只读")
    check(parser.parse_args())
