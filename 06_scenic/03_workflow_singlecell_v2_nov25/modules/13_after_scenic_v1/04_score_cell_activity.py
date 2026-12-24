"""为一个器官的原始细胞计算 AUCell。输入模块 03 的 counts 和模块 11 的 regulon 成员。
输出 cell_AUC.csv、细胞测序深度标记、成员数以及每个样本内各细胞类型的平均 AUC。
"""

import argparse
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csc_matrix
from ctxcore.genesig import GeneSignature
from pyscenic.aucell import aucell

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config_utils import new_output_dir, read_yaml


def main():
    import os

    if os.environ.get("SCENIC_STAGE") != "1":
        raise RuntimeError("Use workflow.py")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True)
    parser.add_argument("--organ", required=True)
    args = parser.parse_args()
    cfg = read_yaml(args.config)
    params = cfg["parameters"]
    if args.organ not in params["organ_order"]:
        raise ValueError("器官不在 parameters.organ_order 中")
    source = Path(cfg["outputs"]["cell_inputs"]) / args.organ
    expected = (
        (Path(cfg["outputs"]["metacells"]) / "training_genes.txt")
        .read_text()
        .splitlines()
    )
    dest = Path(cfg["outputs"]["cell_activity"]) / args.organ
    if dest.exists():
        raise FileExistsError(f"输出目录已存在：{dest}")

    genes = (source / "genes.txt").read_text().splitlines()
    if genes != expected or len(set(genes)) != len(genes):
        raise ValueError("Training universe/order mismatch")
    cells = pd.read_csv(source / "cells.tsv", sep="\t", dtype={"cell": str}).set_index(
        "cell"
    )
    if not cells.index.is_unique or not cells.organ.eq(args.organ).all():
        raise ValueError("细胞编号重复或器官标签不一致")
    pairs = pd.read_csv(cfg["inputs"]["pairs"], sep="\t")
    members = pairs.groupby("regulon")["target_gene"].agg(set)
    universe = set(genes)
    coverage = pd.DataFrame(
        {
            "n_members": members.map(len),
            "n_in_RNA": members.map(lambda group: len(group & universe)),
        }
    )
    minimum = params["aucell"]["min_members"]
    coverage["used"] = coverage.n_in_RNA >= minimum
    sets = [
        GeneSignature(name=name, gene2weight=sorted(members[name] & universe))
        for name in coverage.index[coverage.used]
    ]
    if not sets:
        raise ValueError("没有 regulon 在当前 RNA 基因集中达到成员数门槛")
    batch = params["singlecell_batch_size"]
    fraction = params["aucell"]["auc_fraction"]
    if batch < 1 or minimum < 1 or not 0 < fraction < 1:
        raise ValueError("请检查单细胞评分参数")
    cells["below_rank_window"] = cells.detected_genes < int(
        np.ceil(len(genes) * fraction)
    )
    scores = pd.DataFrame(np.nan, index=cells.index, columns=[s.name for s in sets])
    with h5py.File(source / "counts_csc.h5") as f:
        pointer = f["p"][:].ravel()
        if len(pointer) != len(cells) + 1 or pointer[-1] != f["x"].size:
            raise ValueError("counts 维度与细胞表不匹配")
        for start in range(0, len(cells), batch):
            end = min(start + batch, len(cells))
            left, right = pointer[start], pointer[end]
            counts = csc_matrix(
                (
                    f["x"][left:right],
                    f["i"][left:right],
                    pointer[start : end + 1] - left,
                ),
                shape=(len(genes), end - start),
            )
            expr = pd.DataFrame(
                counts.T.toarray(), index=cells.index[start:end], columns=genes
            )
            expr = expr.loc[cells.detected_genes.iloc[start:end] > 0]
            if not expr.empty:
                # 各批使用同一基因顺序和种子，表达值并列的处理一致。
                result = aucell(
                    expr,
                    sets,
                    auc_threshold=fraction,
                    noweights=True,
                    normalize=False,
                    seed=params["aucell"]["seed"],
                    num_workers=1,
                )
                if not np.isfinite(result.to_numpy()).all():
                    raise ValueError("AUCell 产生非有限评分")
                scores.loc[result.index, result.columns] = result
    scored = cells.detected_genes > 0
    if not scores.loc[scored].notna().all().all():
        raise ValueError("部分有表达的细胞缺少 AUCell 评分")
    new_output_dir(dest)
    coverage.to_csv(dest / "regulon_coverage.tsv", sep="\t")
    cells.to_csv(dest / "cells_qc.tsv", sep="\t")
    scores.to_csv(dest / "cell_AUC.csv", na_rep="NA")
    groups = [cells["replicate"], cells["cell_type"]]
    means = scores.groupby(groups, dropna=False).mean()
    means.insert(0, "n_scored", scored.groupby(groups, dropna=False).sum())
    means.insert(0, "n_cells", scored.groupby(groups, dropna=False).size())
    means.to_csv(dest / "replicate_cell_type_mean_AUC.tsv", sep="\t", na_rep="NA")


if __name__ == "__main__":
    main()
