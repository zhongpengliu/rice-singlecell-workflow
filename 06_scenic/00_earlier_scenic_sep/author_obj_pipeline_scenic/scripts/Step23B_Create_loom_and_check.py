#!/usr/bin/env python3
"""Step 23B：建立pySCENIC loom，并检查水稻参考数据库的基因ID。"""

import argparse
import csv
import json
import os
from pathlib import Path

import loompy
import numpy as np
from scipy.io import mmread


def read_lines(path):
    with open(path, encoding="utf-8") as handle:
        return [line.strip() for line in handle if line.strip()]


def read_metadata(path):
    with open(path, newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    required = {"cell_id", "sample", "tissue", "cell_type", "author_cell_id"}
    if not rows or not required.issubset(rows[0]):
        raise ValueError("细胞metadata为空或缺少必需字段")
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", required=True)
    parser.add_argument("--reference-dir", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--minimum-db-overlap-percent", type=float, default=80.0)
    parser.add_argument("--minimum-expressed-tfs", type=int, default=100)
    args = parser.parse_args()

    input_dir = Path(args.input_dir)
    reference_dir = Path(args.reference_dir)
    output = Path(args.output)

    matrix_file = input_dir / "rice_SCENIC_expression_genes_by_cells.mtx.gz"
    genes_file = input_dir / "rice_SCENIC_genes.txt"
    cells_file = input_dir / "rice_SCENIC_cells.txt"
    metadata_file = input_dir / "rice_SCENIC_cell_metadata.csv"
    tf_file = reference_dir / "Rice_plantTFDB_TF_list.txt"
    motif_file = reference_dir / "rice_plantTFDB_motif.tbl"
    ranking_files = sorted(reference_dir.glob(
        "Rice_gene_tss*.genes_vs_motifs.rankings.feather"
    ))

    required_files = [matrix_file, genes_file, cells_file, metadata_file,
                      tf_file, motif_file]
    missing = [str(path) for path in required_files if not path.is_file()]
    if missing:
        raise FileNotFoundError("缺少文件：\n" + "\n".join(missing))
    if not ranking_files:
        raise FileNotFoundError("没有找到水稻cisTarget rankings.feather文件")

    print("读取Matrix Market稀疏矩阵……", flush=True)
    matrix = mmread(matrix_file).tocsc()
    genes = read_lines(genes_file)
    cells = read_lines(cells_file)
    metadata = read_metadata(metadata_file)

    if matrix.shape != (len(genes), len(cells)):
        raise ValueError("矩阵维度与基因数、细胞数不一致")
    if len(set(genes)) != len(genes):
        raise ValueError("存在重复基因名")
    if len(set(cells)) != len(cells):
        raise ValueError("存在重复细胞名")
    metadata_cells = [row["cell_id"] for row in metadata]
    if len(set(metadata_cells)) != len(metadata_cells):
        raise ValueError("metadata存在重复cell_id")
    metadata_by_cell = {row["cell_id"]: row for row in metadata}
    if set(metadata_by_cell) != set(cells):
        raise ValueError("metadata与表达矩阵的细胞集合不一致")
    metadata = [metadata_by_cell[cell] for cell in cells]

    tf_names = {line.split("\t")[0] for line in read_lines(tf_file)}
    expressed_genes = set(genes)
    expressed_tfs = expressed_genes.intersection(tf_names)
    if not expressed_tfs:
        raise ValueError(
            "TF列表与表达矩阵没有同名基因；请检查LOC-Os、LOC_Os等ID格式"
        )
    if len(expressed_tfs) < args.minimum_expressed_tfs:
        raise ValueError(
            f"表达矩阵只匹配到{len(expressed_tfs)}个TF，低于安全阈值"
            f"{args.minimum_expressed_tfs}；请检查基因ID格式"
        )

    # 用pySCENIC的ctxcore读取数据库基因，避免猜测feather内部格式。
    from ctxcore.rnkdb import opendb

    database_checks = []
    for ranking_file in ranking_files:
        database = opendb(str(ranking_file), name=ranking_file.stem)
        database_genes = set(map(str, database.genes))
        overlap = expressed_genes.intersection(database_genes)
        database_checks.append({
            "database": str(ranking_file),
            "database_genes": len(database_genes),
            "expression_genes_in_database": len(overlap),
            "expression_overlap_percent": round(
                100 * len(overlap) / len(expressed_genes), 2
            ),
        })
        if not overlap:
            raise ValueError(
                f"表达矩阵与数据库没有同名基因：{ranking_file.name}"
            )
        overlap_percent = 100 * len(overlap) / len(expressed_genes)
        if overlap_percent < args.minimum_db_overlap_percent:
            raise ValueError(
                f"表达基因与{ranking_file.name}的重叠率只有"
                f"{overlap_percent:.2f}%，低于安全阈值"
                f"{args.minimum_db_overlap_percent:.2f}%；请检查基因ID和参考版本"
            )

    # pySCENIC的部分步骤可能把矩阵转成float64稠密矩阵；提前报告底盘内存。
    estimated_dense_gib = (
        len(genes) * len(cells) * np.dtype(np.float64).itemsize / 1024 ** 3
    )

    matrix.eliminate_zeros()
    n_gene = np.asarray(matrix.getnnz(axis=0)).ravel().astype(np.int32)
    n_umi = np.asarray(matrix.sum(axis=0)).ravel()
    row_attrs = {"Gene": np.asarray(genes, dtype=object)}
    col_attrs = {
        "CellID": np.asarray(cells, dtype=object),
        "Sample": np.asarray([row["sample"] for row in metadata], dtype=object),
        "Tissue": np.asarray([row["tissue"] for row in metadata], dtype=object),
        "CellType": np.asarray([row["cell_type"] for row in metadata], dtype=object),
        "AuthorCellID": np.asarray(
            [row["author_cell_id"] for row in metadata], dtype=object
        ),
        "nGene": n_gene,
        "nUMI": n_umi,
    }

    output.parent.mkdir(parents=True, exist_ok=True)
    temporary_output = output.with_suffix(output.suffix + ".tmp")
    if temporary_output.exists():
        temporary_output.unlink()
    print("写入loom文件……", flush=True)
    loompy.create(str(temporary_output), matrix, row_attrs, col_attrs)

    with loompy.connect(str(temporary_output), mode="r", validate=False) as loom:
        if loom.shape != matrix.shape:
            raise ValueError("loom写入后的维度不一致")
        if set(map(str, loom.ra.Gene)) != expressed_genes:
            raise ValueError("loom写入后基因名发生变化")
        if set(map(str, loom.ca.CellID)) != set(cells):
            raise ValueError("loom写入后细胞名发生变化")
    os.replace(temporary_output, output)

    summary = {
        "loom": str(output),
        "genes": len(genes),
        "cells": len(cells),
        "nonzero_values": int(matrix.nnz),
        "estimated_float64_dense_GiB": round(estimated_dense_gib, 2),
        "TFs_in_reference": len(tf_names),
        "expressed_TFs": len(expressed_tfs),
        "motif_annotations": str(motif_file),
        "ranking_databases": database_checks,
    }
    with open(output.parent / "Step23B_input_check.json", "w", encoding="utf-8") as handle:
        json.dump(summary, handle, ensure_ascii=False, indent=2)

    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(f"\nStep23B完成：{output}")


if __name__ == "__main__":
    main()
