#!/usr/bin/env python3
"""只读检查 SCENIC 建库前的 FASTA、motif、注释表和 TF 列表。"""

import argparse
import csv
from pathlib import Path


EXPECTED_GENES = 55986
EXPECTED_MOTIFS = 269
EXPECTED_TFS = 1862


def read_unique_lines(path):
    values = [line.strip() for line in path.read_text(encoding="utf-8").splitlines()
              if line.strip()]
    if len(values) != len(set(values)):
        raise ValueError(f"存在重复行：{path}")
    return values


def check_fasta(path):
    genes = set()
    lengths = []
    current = None
    length = 0
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                if current is not None:
                    lengths.append(length)
                current = line[1:].strip()
                if not current or current in genes:
                    raise ValueError(f"FASTA 标题为空或重复：{current}")
                genes.add(current)
                length = 0
            elif line.strip():
                if current is None:
                    raise ValueError("FASTA 在首个标题前出现序列")
                length += len(line.strip())
    if current is not None:
        lengths.append(length)
    if not lengths or min(lengths) == 0 or max(lengths) > 6001:
        raise ValueError("FASTA 为空，存在空序列，或序列长于 TSS ±3 kb 的 6001 bp")
    return genes, lengths


def check_cb(path, motif_id):
    with path.open(encoding="utf-8") as handle:
        if handle.readline().strip() != f">{motif_id}":
            raise ValueError(f".cb 标题与文件名不符：{path}")
        positions = 0
        for line in handle:
            values = [float(value) for value in line.split()]
            if len(values) != 4 or any(value < 0 for value in values):
                raise ValueError(f".cb 不是四列非负 A/C/G/T 频数：{path}")
            positions += 1
        if positions == 0:
            raise ValueError(f".cb 没有 motif 位置：{path}")


def check(reference_dir):
    fasta = reference_dir / "Rice_gene_tss_updown3k.fasta"
    cb_dir = reference_dir / "motifs_cb_format"
    motif_list = reference_dir / "Rice_cisbp_motifs_list.txt"
    annotation = reference_dir / "rice_plantTFDB_motif.tbl"
    tf_list = reference_dir / "Rice_plantTFDB_TF_list.txt"
    for path in (fasta, cb_dir, motif_list, annotation, tf_list):
        if not path.exists():
            raise FileNotFoundError(f"缺少参考文件：{path}")

    fasta_genes, lengths = check_fasta(fasta)
    motif_ids = read_unique_lines(motif_list)
    tf_ids = read_unique_lines(tf_list)
    cb_files = {path.stem: path for path in cb_dir.glob("*.cb")}
    with annotation.open(newline="", encoding="utf-8") as handle:
        annotations = list(csv.DictReader(handle, delimiter="\t"))
    required = {"#motif_id", "gene_name", "motif_similarity_qvalue",
                "orthologous_identity", "description"}
    if not annotations or not required.issubset(annotations[0]):
        raise ValueError("motif 注释表列名不完整")
    annotation_ids = [row["#motif_id"] for row in annotations]

    if len(fasta_genes) != EXPECTED_GENES:
        raise ValueError(f"FASTA 有 {len(fasta_genes)} 个基因，预期 {EXPECTED_GENES}")
    if len(motif_ids) != EXPECTED_MOTIFS or len(cb_files) != EXPECTED_MOTIFS:
        raise ValueError("motif ID 列表或 .cb 文件数不是 269")
    if len(tf_ids) != EXPECTED_TFS:
        raise ValueError(f"TF 列表有 {len(tf_ids)} 行，预期 {EXPECTED_TFS}")
    if len(annotation_ids) != len(set(annotation_ids)):
        raise ValueError("motif 注释表存在重复 ID")
    if set(motif_ids) != set(cb_files) or set(motif_ids) != set(annotation_ids):
        raise ValueError("motif ID 列表、.cb 文件名与注释表 ID 不一致")

    for motif_id, path in cb_files.items():
        check_cb(path, motif_id)
    for row in annotations:
        expected_gene = row["#motif_id"].replace("LOC_Os", "LOC-Os", 1)
        if row["gene_name"] != expected_gene or expected_gene not in tf_ids:
            raise ValueError(f"motif–TF 对应或 TF 列表不一致：{row['#motif_id']}")

    print(f"TSS FASTA：{len(fasta_genes)} 个基因；序列长度 {min(lengths)}–{max(lengths)} bp")
    print(f"motif：{len(cb_files)} 个 .cb，{len(motif_ids)} 个列表 ID，{len(annotations)} 行注释")
    print(f"TF 列表：{len(tf_ids)} 个基因")
    print(f"motif 对应 TF 在 FASTA 中：{sum(row['gene_name'] in fasta_genes for row in annotations)} / {len(annotations)}")
    print("参考文件检查通过；此脚本未运行 cisTarget 建库。")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-dir", type=Path, required=True,
                        help="集群 scenic/reference 目录")
    arguments = parser.parse_args()
    check(arguments.reference_dir)
