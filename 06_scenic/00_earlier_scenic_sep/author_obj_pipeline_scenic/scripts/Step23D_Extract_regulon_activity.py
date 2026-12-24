#!/usr/bin/env python3
"""Step 23D：提取AUCell矩阵，并按作者注释汇总regulon活性。"""

import argparse
import csv
from pathlib import Path

import h5py
import loompy
import numpy as np


def as_text(values):
    return np.asarray([
        value.decode("utf-8") if isinstance(value, bytes) else str(value)
        for value in values
    ])


def read_metadata(path):
    with open(path, newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise ValueError("metadata为空")
    return rows


def write_group_mean(path, labels, regulons, auc):
    groups = sorted(set(labels))
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["group", *regulons])
        for group in groups:
            indices = np.flatnonzero(labels == group)
            writer.writerow([group, *auc[indices, :].mean(axis=0)])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--auc-loom", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args()

    auc_loom = Path(args.auc_loom)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    with loompy.connect(str(auc_loom), mode="r", validate=False) as loom:
        cells = as_text(loom.ca.CellID)
        raw_auc = loom.ca.RegulonsAUC

    if raw_auc.dtype.names is None:
        raise ValueError("RegulonsAUC不是预期的结构化数组")
    regulons = list(raw_auc.dtype.names)
    if not regulons:
        raise ValueError("AUCell loom中没有regulon")
    auc = np.column_stack([raw_auc[name] for name in regulons]).astype(
        np.float32, copy=False
    )
    if auc.shape[0] != len(cells) or not np.isfinite(auc).all():
        raise ValueError("AUCell矩阵维度错误或包含非有限值")
    if np.all(auc == 0):
        raise ValueError("全部regulon AUC均为0，请检查ctx和AUCell输入")

    metadata = read_metadata(args.metadata)
    metadata_by_cell = {row["cell_id"]: row for row in metadata}
    if len(metadata_by_cell) != len(metadata):
        raise ValueError("metadata存在重复cell_id")
    if set(metadata_by_cell) != set(cells):
        raise ValueError("AUCell loom与metadata的细胞集合不一致")
    metadata = [metadata_by_cell[cell] for cell in cells]

    h5_path = output_dir / "regulon_activity_cells_by_regulons.h5"
    string_type = h5py.string_dtype(encoding="utf-8")
    with h5py.File(h5_path, "w") as handle:
        handle.create_dataset(
            "auc", data=auc, compression="gzip", compression_opts=4,
            chunks=(min(1000, auc.shape[0]), min(64, auc.shape[1]))
        )
        handle.create_dataset(
            "cell_id", data=cells.astype(object), dtype=string_type
        )
        handle.create_dataset(
            "regulon", data=np.asarray(regulons, dtype=object), dtype=string_type
        )

    tissue = np.asarray([row["tissue"] for row in metadata])
    sample = np.asarray([row["sample"] for row in metadata])
    cell_type = np.asarray([row["cell_type"] for row in metadata])
    tissue_cell_type = np.asarray([
        f"{row['tissue']} | {row['cell_type']}" for row in metadata
    ])

    write_group_mean(output_dir / "mean_AUC_by_tissue.csv", tissue, regulons, auc)
    write_group_mean(output_dir / "mean_AUC_by_sample.csv", sample, regulons, auc)
    write_group_mean(output_dir / "mean_AUC_by_cell_type.csv", cell_type, regulons, auc)
    write_group_mean(
        output_dir / "mean_AUC_by_tissue_and_cell_type.csv",
        tissue_cell_type, regulons, auc
    )

    with open(output_dir / "Step23D_summary.txt", "w", encoding="utf-8") as handle:
        handle.write(f"cells\t{len(cells)}\n")
        handle.write(f"regulons\t{len(regulons)}\n")
        handle.write(f"nonzero_AUC\t{np.count_nonzero(auc)}\n")

    print(f"细胞数：{len(cells)}")
    print(f"regulon数：{len(regulons)}")
    print(f"结果目录：{output_dir}")


if __name__ == "__main__":
    main()
