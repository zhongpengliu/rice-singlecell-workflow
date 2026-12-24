#!/usr/bin/env python3
"""把 PlantTFDB 日本晴水稻 MEME motif 转成 cisTarget 所需参考文件。

输入目录须含 Osj_TF_binding_motifs.meme.gz 和
Osj_TF_binding_motifs_information.txt；输出写回同一目录。
已有 .cb 或同名输出时停止，避免覆盖已核对的结果。
"""

import argparse
import csv
import gzip
import re
from pathlib import Path


def read_meme(path):
    """依次读出 motif ID、矩阵 ID、各位置 A/C/G/T 概率和 nsites。"""
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        lines = handle.readlines()

    i = 0
    while i < len(lines):
        if not lines[i].startswith("MOTIF "):
            i += 1
            continue

        parts = lines[i].split()
        if len(parts) != 3:
            raise ValueError(f"无法解析 MOTIF 行：{lines[i].strip()}")
        gene_id, matrix_id = parts[1:]

        i += 1
        while i < len(lines) and "letter-probability matrix:" not in lines[i]:
            if lines[i].startswith("MOTIF "):
                raise ValueError(f"{gene_id} 缺少概率矩阵")
            i += 1
        if i == len(lines):
            raise ValueError(f"{gene_id} 缺少概率矩阵")

        width_match = re.search(r"\bw=\s*(\d+)", lines[i])
        nsites_match = re.search(r"\bnsites=\s*([\d.]+)", lines[i])
        if width_match is None or nsites_match is None:
            raise ValueError(f"{gene_id} 缺少 w 或 nsites")
        width = int(width_match.group(1))
        nsites = float(nsites_match.group(1))

        matrix = []
        for row in lines[i + 1:i + 1 + width]:
            values = [float(value) for value in row.split()]
            if len(values) != 4 or any(value < 0 for value in values):
                raise ValueError(f"{gene_id} 的 A/C/G/T 矩阵格式错误")
            if abs(sum(values) - 1) > 0.001:
                raise ValueError(f"{gene_id} 的一行概率之和不为 1")
            matrix.append(values)
        if len(matrix) != width:
            raise ValueError(f"{gene_id} 的 motif 宽度不一致")

        yield gene_id, matrix_id, matrix, nsites
        i += width + 1


def prepare(reference_dir):
    meme_file = reference_dir / "Osj_TF_binding_motifs.meme.gz"
    info_file = reference_dir / "Osj_TF_binding_motifs_information.txt"
    cb_dir = reference_dir / "motifs_cb_format"
    motif_list = reference_dir / "Rice_cisbp_motifs_list.txt"
    annotation_file = reference_dir / "rice_plantTFDB_motif.tbl"

    for path in (meme_file, info_file):
        if not path.is_file():
            raise FileNotFoundError(f"缺少输入文件：{path}")
    if motif_list.exists() or annotation_file.exists() or list(cb_dir.glob("*.cb")):
        raise FileExistsError("输出已存在；请保留现有文件，在新的空目录中重建")

    with info_file.open(newline="", encoding="utf-8") as handle:
        info_rows = list(csv.DictReader(handle, delimiter="\t"))
    required = {"Gene_id", "Family", "Matrix_id", "Method", "Datasource", "Datasource_ID"}
    if not info_rows or not required.issubset(info_rows[0]):
        raise ValueError("motif 信息表缺少必需列")
    info_by_gene = {row["Gene_id"]: row for row in info_rows}
    if len(info_by_gene) != len(info_rows):
        raise ValueError("信息表 Gene_id 重复")

    motifs = list(read_meme(meme_file))
    motif_ids = [gene for gene, _, _, _ in motifs]
    if len(motif_ids) != len(set(motif_ids)) or set(motif_ids) != set(info_by_gene):
        raise ValueError("MEME motif ID 与信息表 Gene_id 不一致")
    for gene, matrix_id, _, _ in motifs:
        if matrix_id != info_by_gene[gene]["Matrix_id"]:
            raise ValueError(f"{gene} 的 Matrix_id 不一致")

    cb_dir.mkdir(parents=True, exist_ok=True)
    for gene, _, matrix, nsites in motifs:
        # MEME 给概率；乘 nsites 得到近似的 A/C/G/T 频数。
        with (cb_dir / f"{gene}.cb").open("w", encoding="utf-8") as handle:
            handle.write(f">{gene}\n")
            for position in matrix:
                handle.write("\t".join(f"{p * nsites:.6f}" for p in position) + "\n")

    motif_list.write_text("\n".join(sorted(motif_ids)) + "\n", encoding="utf-8")
    with annotation_file.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["#motif_id", "gene_name", "motif_similarity_qvalue",
                         "orthologous_identity", "description"])
        for gene in sorted(motif_ids):
            row = info_by_gene[gene]
            description = "; ".join(["PlantTFDB Osj", row["Family"], row["Matrix_id"],
                                       row["Method"], row["Datasource"], row["Datasource_ID"]])
            # 0/0 仅为 pySCENIC 格式占位，不是实测的显著性或同源性。
            writer.writerow([gene, gene.replace("LOC_Os", "LOC-Os", 1), 0, 0, description])

    print(f"已生成 {len(motif_ids)} 个 .cb、motif ID 列表和 motif–TF 注释表")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-dir", type=Path, required=True,
                        help="含两个 PlantTFDB 原始文件的目录；输出也写入该目录")
    arguments = parser.parse_args()
    prepare(arguments.reference_dir)
