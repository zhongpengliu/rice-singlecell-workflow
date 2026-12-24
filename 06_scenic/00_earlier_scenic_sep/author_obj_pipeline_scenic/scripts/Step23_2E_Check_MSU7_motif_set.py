#!/usr/bin/env python3
"""检查一套标准化的 MSU7 cisTarget motif 输入是否内部一致。"""

import argparse
import csv
import gzip
import re
from pathlib import Path


MSU = re.compile(r"^LOC-Os\d{2}g\d+$")


def nonempty_lines(path):
    return [line.strip() for line in path.read_text().splitlines() if line.strip()]


def read_gtf_genes(path):
    if path is None:
        return None
    opener = gzip.open if path.suffix == ".gz" else open
    pattern = re.compile(r'gene_id[ ="]+([^";\s]+)')
    genes = set()
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            match = pattern.search(fields[8])
            if match:
                gene = re.sub(r"\.\d+$", "", match.group(1)).replace("LOC_Os", "LOC-Os")
                if MSU.fullmatch(gene):
                    genes.add(gene)
    if not genes:
        raise ValueError(f"GTF 中没有 MSU7 LOC_Os 基因：{path}")
    return genes


def check_cb(path, expected_id):
    lines = nonempty_lines(path)
    if not lines or lines[0] != f">{expected_id}":
        raise ValueError(f".cb 标题与文件名不一致：{path}")
    if len(lines) < 2:
        raise ValueError(f".cb 没有矩阵行：{path}")
    for line_no, line in enumerate(lines[1:], start=2):
        fields = line.split()
        if len(fields) != 4:
            raise ValueError(f"{path}:{line_no} 不是 A/C/G/T 四列")
        try:
            values = [float(x) for x in fields]
        except ValueError as exc:
            raise ValueError(f"{path}:{line_no} 含非数值") from exc
        if any(value < 0 for value in values) or sum(values) <= 0:
            raise ValueError(f"{path}:{line_no} 数值无效")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--set-dir", required=True)
    parser.add_argument("--msu-gtf")
    args = parser.parse_args()

    set_dir = Path(args.set_dir).expanduser().resolve()
    cb_dir = set_dir / "motifs_cb_format"
    motif_list_file = set_dir / "motifs_list.txt"
    annotation_file = set_dir / "motif_annotations.tbl"
    tf_list_file = set_dir / "TF_list.txt"
    for path in (cb_dir, motif_list_file, annotation_file, tf_list_file):
        if not path.exists():
            raise FileNotFoundError(path)

    motif_ids = nonempty_lines(motif_list_file)
    if len(motif_ids) != len(set(motif_ids)):
        raise ValueError("motifs_list.txt 存在重复 ID")
    motif_set = set(motif_ids)

    cb_files = sorted(cb_dir.glob("*.cb"))
    cb_ids = {path.stem for path in cb_files}
    if motif_set != cb_ids:
        raise ValueError(
            f"motif 列表和 .cb 不一致；列表独有={sorted(motif_set-cb_ids)[:5]}；"
            f".cb 独有={sorted(cb_ids-motif_set)[:5]}"
        )
    for path in cb_files:
        check_cb(path, path.stem)

    with annotation_file.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"#motif_id", "gene_name"}
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise ValueError(f"注释表必须包含 {sorted(required)}")
        annotations = list(reader)
    annotation_motifs = {row["#motif_id"] for row in annotations}
    annotation_tfs = {row["gene_name"] for row in annotations}
    if not annotation_motifs.issubset(motif_set):
        raise ValueError(f"注释表含数据库不存在的 motif：{sorted(annotation_motifs-motif_set)[:10]}")
    invalid_ids = sorted(gene for gene in annotation_tfs if not MSU.fullmatch(gene))
    if invalid_ids:
        raise ValueError(f"注释表含非 MSU7 LOC-Os ID：{invalid_ids[:10]}")

    tf_list = set(nonempty_lines(tf_list_file))
    if not annotation_tfs.issubset(tf_list):
        raise ValueError(f"TF_list 缺少注释表 TF：{sorted(annotation_tfs-tf_list)[:10]}")

    gtf_genes = read_gtf_genes(Path(args.msu_gtf).resolve()) if args.msu_gtf else None
    if gtf_genes is not None and not annotation_tfs.issubset(gtf_genes):
        raise ValueError(f"注释 TF 不在 MSU7 GTF：{sorted(annotation_tfs-gtf_genes)[:10]}")

    print("检查通过：", set_dir)
    print("motif 数：", len(motif_set))
    print("motif-TF 关系数：", len(annotations))
    print("具有 motif 的 MSU7 TF 数：", len(annotation_tfs))
    print("TF_list 基因数：", len(tf_list))
    if gtf_genes is not None:
        print("MSU7 GTF 基因数：", len(gtf_genes))


if __name__ == "__main__":
    main()
