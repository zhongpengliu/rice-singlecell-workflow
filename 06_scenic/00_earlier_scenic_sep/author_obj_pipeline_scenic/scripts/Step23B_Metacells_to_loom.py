#!/usr/bin/env python3
"""检查水稻 metacell 输入，并生成 pySCENIC 需要的 loom。"""

import csv
import json
import os
from pathlib import Path

import loompy
import numpy as np
from ctxcore.rnkdb import opendb
from scipy.io import mmread


ROOT = Path("/public/home/liuzhongpeng/rice_singlecell_atlas/scenic")
INPUT = ROOT / "input_metacells"
REFERENCE = ROOT / "reference"
MATRIX = INPUT / "rice_SCENIC_metacell_expression.mtx.gz"
GENES = INPUT / "rice_SCENIC_metacell_genes.txt"
META_IDS = INPUT / "rice_SCENIC_metacell_ids.txt"
METADATA = INPUT / "rice_SCENIC_metacell_metadata.csv"
DB = REFERENCE / "Rice_gene_tss_updown3k.genes_vs_motifs.rankings.feather"
TF_FILE = REFERENCE / "Rice_plantTFDB_TF_list.txt"
OUTPUT = INPUT / "rice_SCENIC_metacells.loom"


def read_lines(path):
    return [line.strip() for line in path.read_text().splitlines() if line.strip()]


def main():
    for path in (MATRIX, GENES, META_IDS, METADATA, DB, TF_FILE):
        if not path.is_file() or path.stat().st_size == 0:
            raise FileNotFoundError(f"缺少非空文件：{path}")
    if OUTPUT.exists():
        raise FileExistsError(f"loom 已存在，未覆盖：{OUTPUT}")

    genes = read_lines(GENES)
    metacells = read_lines(META_IDS)
    matrix = mmread(MATRIX).tocsc()
    if matrix.shape != (len(genes), len(metacells)):
        raise ValueError("矩阵维度与基因、metacell ID 数量不一致")
    if len(genes) != len(set(genes)) or len(metacells) != len(set(metacells)):
        raise ValueError("基因或 metacell ID 重复")
    if not np.isfinite(matrix.data).all() or (matrix.data < 0).any():
        raise ValueError("表达矩阵含负数或非有限数值")

    with METADATA.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    required = {"metacell_id", "tissue", "sample", "cell_type", "cells_merged"}
    if not rows or not required.issubset(rows[0]):
        raise ValueError("metacell 注释表缺少必需列")
    by_id = {row["metacell_id"]: row for row in rows}
    if len(by_id) != len(rows) or set(by_id) != set(metacells):
        raise ValueError("metacell 注释表与表达矩阵的列 ID 不一致")
    rows = [by_id[name] for name in metacells]

    # 用 pySCENIC 自己的数据库读取器复核基因，而不是只检查文件名。
    database = opendb(str(DB), name="rice_tss_updown3k")
    database_genes = set(map(str, database.genes))
    if not set(genes).issubset(database_genes):
        raise ValueError("有表达基因不在 cisTarget 数据库中")
    tf_genes = set(read_lines(TF_FILE))
    expressed_tfs = set(genes) & tf_genes
    if len(expressed_tfs) < 100:
        raise ValueError("表达基因中匹配的 TF 少于 100 个；请检查基因 ID")

    attrs = {
        "MetaCellID": np.array(metacells, dtype=object),
        "Tissue": np.array([row["tissue"] for row in rows], dtype=object),
        "Sample": np.array([row["sample"] for row in rows], dtype=object),
        "CellType": np.array([row["cell_type"] for row in rows], dtype=object),
        "CellsMerged": np.array([row["cells_merged"] for row in rows], dtype=object),
    }
    temporary = OUTPUT.with_suffix(".loom.partial")
    if temporary.exists():
        raise FileExistsError(f"上次留下临时文件，请先检查：{temporary}")
    try:
        loompy.create(str(temporary), matrix, {"Gene": np.array(genes, dtype=object)}, attrs)
        with loompy.connect(str(temporary), mode="r", validate=False) as loom:
            if loom.shape != matrix.shape:
                raise ValueError("loom 写入后维度不一致")
        os.rename(temporary, OUTPUT)
    finally:
        if temporary.exists():
            temporary.unlink()

    summary = {
        "loom": str(OUTPUT),
        "genes": len(genes),
        "metacells": len(metacells),
        "database_genes": len(database_genes),
        "expressed_TFs": len(expressed_tfs),
        "matrix_nonzero_entries": int(matrix.nnz),
    }
    (INPUT / "Step23B_metacell_input_check.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
