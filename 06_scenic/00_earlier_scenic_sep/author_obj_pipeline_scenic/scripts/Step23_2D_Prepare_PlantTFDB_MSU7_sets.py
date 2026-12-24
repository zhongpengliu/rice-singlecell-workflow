#!/usr/bin/env python3
"""把 PlantTFDB 日本晴 motif 分成水稻直接证据、跨物种转移和全集三套 MSU7 输入。"""

import argparse
import csv
import gzip
import re
from pathlib import Path


def normalize_msu(value):
    gene = re.sub(r"\.\d+$", "", value.strip())
    return gene.replace("LOC_Os", "LOC-Os", 1)


def read_meme(path):
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        lines = handle.readlines()
    i = 0
    while i < len(lines):
        if not lines[i].startswith("MOTIF "):
            i += 1
            continue
        fields = lines[i].split()
        if len(fields) != 3:
            raise ValueError(f"无法解析：{lines[i].strip()}")
        gene, matrix_id = fields[1:]
        i += 1
        while i < len(lines) and "letter-probability matrix:" not in lines[i]:
            i += 1
        if i == len(lines):
            raise ValueError(f"{gene} 缺少概率矩阵")
        width = int(re.search(r"\bw=\s*(\d+)", lines[i]).group(1))
        nsites = float(re.search(r"\bnsites=\s*([\d.]+)", lines[i]).group(1))
        matrix = []
        for line in lines[i + 1:i + 1 + width]:
            values = [float(x) for x in line.split()]
            if len(values) != 4:
                raise ValueError(f"{gene} 不是 A/C/G/T 四列")
            matrix.append([value * nsites for value in values])
        yield gene, matrix_id, matrix
        i += width + 1


def read_candidate_tfs(path):
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None or "Gene_ID" not in reader.fieldnames:
            raise ValueError("Osj_TF_list.txt.gz 缺少 Gene_ID")
        return sorted({normalize_msu(row["Gene_ID"]) for row in reader if row["Gene_ID"].strip()})


def namespaced(gene):
    return "PlantTFDB_" + gene


def write_set(name, records, matrices, outroot):
    outdir = outroot / name
    cb_dir = outdir / "motifs_cb_format"
    cb_dir.mkdir(parents=True, exist_ok=True)
    motif_ids = sorted({record["motif_id"] for record in records})
    tfs = sorted({record["gene_name"] for record in records})

    for motif_id in motif_ids:
        with (cb_dir / f"{motif_id}.cb").open("w") as handle:
            handle.write(f">{motif_id}\n")
            for position in matrices[motif_id]:
                handle.write("\t".join(f"{value:.6f}" for value in position) + "\n")
    (outdir / "motifs_list.txt").write_text("\n".join(motif_ids) + "\n")
    (outdir / "TF_list.txt").write_text("\n".join(tfs) + "\n")

    fields = [
        "#motif_id", "motif_name", "motif_description", "source_name",
        "source_version", "gene_name", "motif_similarity_qvalue",
        "similar_motif_id", "similar_motif_description", "orthologous_identity",
        "orthologous_gene_name", "orthologous_species", "description",
    ]
    with (outdir / "motif_annotations.tbl").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for record in sorted(records, key=lambda x: x["motif_id"]):
            direct = record["evidence_class"] == "rice_direct"
            writer.writerow({
                "#motif_id": record["motif_id"],
                "motif_name": record["matrix_id"],
                "motif_description": record["family"],
                "source_name": "PlantTFDB",
                "source_version": "v5.0",
                "gene_name": record["gene_name"],
                "motif_similarity_qvalue": 0,
                "similar_motif_id": "None",
                "similar_motif_description": "None",
                "orthologous_identity": 1 if direct else 0,
                "orthologous_gene_name": record["source_gene"],
                "orthologous_species": "Oryza sativa japonica" if direct else "see description",
                "description": (
                    f"PlantTFDB Osj; evidence={record['evidence_class']}; "
                    f"method={record['method']}; datasource={record['datasource']}; "
                    f"datasource_id={record['datasource_id']}"
                ),
            })
    print(f"{name}: {len(motif_ids)} motifs / {len(tfs)} MSU7 TFs")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", required=True)
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()
    input_dir = Path(args.input_dir).expanduser().resolve()
    outdir = Path(args.outdir).expanduser().resolve()

    meme = input_dir / "Osj_TF_binding_motifs.meme.gz"
    info = input_dir / "Osj_TF_binding_motifs_information.txt"
    tf_file = input_dir / "Osj_TF_list.txt.gz"
    for path in (meme, info, tf_file):
        if not path.is_file():
            raise FileNotFoundError(path)

    with info.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    info_by_gene = {row["Gene_id"]: row for row in rows}
    if len(info_by_gene) != len(rows):
        raise ValueError("PlantTFDB 信息表 Gene_id 重复")

    records = []
    matrices = {}
    for source_gene, matrix_id, matrix in read_meme(meme):
        row = info_by_gene.get(source_gene)
        if row is None or row["Matrix_id"] != matrix_id:
            raise ValueError(f"{source_gene} 的 MEME 与信息表不一致")
        direct = row["Datasource"].startswith("PMID:")
        motif_id = namespaced(source_gene)
        matrices[motif_id] = matrix
        records.append({
            "motif_id": motif_id,
            "matrix_id": matrix_id,
            "source_gene": source_gene,
            "gene_name": normalize_msu(source_gene),
            "family": row["Family"],
            "method": row["Method"],
            "datasource": row["Datasource"],
            "datasource_id": row["Datasource_ID"],
            "evidence_class": "rice_direct" if direct else "cross_species_transfer",
        })

    outdir.mkdir(parents=True, exist_ok=True)
    candidates = read_candidate_tfs(tf_file)
    (outdir / "candidate_TF_list_MSU7.txt").write_text("\n".join(candidates) + "\n")

    direct = [record for record in records if record["evidence_class"] == "rice_direct"]
    transferred = [record for record in records if record["evidence_class"] == "cross_species_transfer"]
    write_set("rice_direct_MSU7", direct, matrices, outdir)
    write_set("cross_species_transfer_MSU7", transferred, matrices, outdir)
    write_set("all_MSU7", records, matrices, outdir)
    print(f"Candidate TF list: {len(candidates)} MSU7 loci")


if __name__ == "__main__":
    main()
