#!/usr/bin/env python3
"""把已下载的 JASPAR 水稻 motif 整理为严格的 MSU7/pySCENIC 输入。

输出的 TF ID 统一为表达矩阵使用的 LOC-Os... 格式。脚本不会猜测基因符号：
无法直接或经 RAP–MSU 表唯一映射的 TF 会写入 unresolved_symbol_map.tsv，
用户核对后可在 manual_symbol_to_msu.tsv 中补充，再重新运行本脚本。
"""

import argparse
import csv
import gzip
import json
import re
from collections import defaultdict
from pathlib import Path


MSU_PATTERN = re.compile(r"LOC[-_]Os\d{2}g\d+(?:\.\d+)?", re.IGNORECASE)
RAP_PATTERN = re.compile(r"Os\d{2}g\d{7}(?:-\d+)?", re.IGNORECASE)
COLLECTIONS = ("CORE", "UNVALIDATED")


def normalize_msu(value):
    """LOC_Os01g01010.1 或 LOC-Os01g01010 转成 LOC-Os01g01010。"""
    match = MSU_PATTERN.search(value or "")
    if match is None:
        return None
    gene = match.group(0).replace("LOC_", "LOC-", 1)
    gene = re.sub(r"\.\d+$", "", gene)
    return "LOC-Os" + gene.split("Os", 1)[1]


def normalize_rap(value):
    """把 OS02G0104500 等写法统一成 Os02g0104500。"""
    match = RAP_PATTERN.search(value or "")
    if match is None:
        return None
    gene = re.sub(r"-\d+$", "", match.group(0))
    return "Os" + gene[2:4] + "g" + gene[5:]


def open_text(path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def read_msu7_genes(gtf_path):
    """从 MSU7 GTF 的 gene_id 中取得允许保留的基因集合。"""
    genes = set()
    gene_id_pattern = re.compile(r'gene_id[ ="]+([^";\s]+)')
    with open_text(gtf_path) as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            match = gene_id_pattern.search(fields[8])
            if match:
                gene = normalize_msu(match.group(1))
                if gene:
                    genes.add(gene)
    if not genes:
        raise ValueError(f"没有从 GTF 读到 LOC_Os 基因：{gtf_path}")
    return genes


def read_rap_msu(path):
    """RAP ID 对应到去掉转录本后缀的 MSU7 locus；保留一对多供审计。"""
    mapping = defaultdict(set)
    with open_text(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if not fields:
                continue
            rap = normalize_rap(fields[0])
            if rap is None:
                continue
            for token in fields[1:]:
                for item in token.split(","):
                    msu = normalize_msu(item.strip())
                    if msu:
                        mapping[rap].add(msu)
    if not mapping:
        raise ValueError(f"RAP–MSU 对照表为空：{path}")
    return mapping


def read_manual_map(path):
    """读取人工核对的 jaspar_name -> msu_gene_id 对应关系。"""
    mapping = defaultdict(set)
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["jaspar_name", "msu_gene_id"])
        return mapping

    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"jaspar_name", "msu_gene_id"}
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise ValueError(f"人工映射表必须包含 {sorted(required)}：{path}")
        for row in reader:
            name = row["jaspar_name"].strip()
            msu = normalize_msu(row["msu_gene_id"].strip())
            if name and msu:
                mapping[name.casefold()].add(msu)
    return mapping


def map_tf(profile, rap_msu, manual_map, msu7_genes):
    """返回 (状态, 方法, MSU基因集合)。只接受唯一 locus。"""
    name = str(profile.get("name", "")).strip()

    direct = normalize_msu(name)
    if direct:
        genes = {direct}
        method = "JASPAR名称本身是MSU ID"
    else:
        rap = normalize_rap(name)
        if rap:
            genes = set(rap_msu.get(rap, set()))
            method = f"RAP-MSU:{rap}"
        else:
            genes = set(manual_map.get(name.casefold(), set()))
            method = "manual_symbol_to_msu.tsv"

    if not genes:
        return "unresolved", method, set()
    if len(genes) > 1:
        return "ambiguous", method, genes

    gene = next(iter(genes))
    if gene not in msu7_genes:
        return "not_in_msu7_gtf", method, genes
    return "mapped", method, genes


def validate_pfm(profile):
    pfm = profile.get("pfm", {})
    if set(pfm) != set("ACGT"):
        raise ValueError(f"{profile.get('matrix_id')} 的 PFM 缺少 A/C/G/T")
    lengths = {len(pfm[base]) for base in "ACGT"}
    if len(lengths) != 1 or next(iter(lengths)) == 0:
        raise ValueError(f"{profile.get('matrix_id')} 的 PFM 长度异常")
    for base in "ACGT":
        if any(float(value) < 0 for value in pfm[base]):
            raise ValueError(f"{profile.get('matrix_id')} 的 PFM 存在负数")
    return pfm, next(iter(lengths))


def write_cb(profile, output):
    """JASPAR PFM 已经是 A/C/G/T 频数，逐位置写为 Cluster-Buster 格式。"""
    pfm, width = validate_pfm(profile)
    matrix_id = profile["matrix_id"]
    with output.open("w") as handle:
        handle.write(f">{matrix_id}\n")
        for index in range(width):
            handle.write("\t".join(f"{float(pfm[base][index]):.6f}" for base in "ACGT") + "\n")


def profile_species(profile):
    return ";".join(str(x.get("name", "")) for x in profile.get("species", []))


def prepare_collection(collection, jaspar_dir, rap_msu, manual_map, msu7_genes):
    profile_dir = jaspar_dir / "original" / collection / "profiles_json"
    if not profile_dir.is_dir():
        raise FileNotFoundError(f"缺少下载目录：{profile_dir}")

    output_dir = jaspar_dir / f"{collection}_MSU7"
    cb_dir = output_dir / "motifs_cb_format"
    cb_dir.mkdir(parents=True, exist_ok=True)

    mapped = []
    audit = []
    unresolved = []

    for profile_file in sorted(profile_dir.glob("*.json")):
        with profile_file.open() as handle:
            profile = json.load(handle)
        validate_pfm(profile)

        status, method, genes = map_tf(profile, rap_msu, manual_map, msu7_genes)
        row = {
            "collection": collection,
            "matrix_id": profile.get("matrix_id", ""),
            "jaspar_tf_name": profile.get("name", ""),
            "species": profile_species(profile),
            "uniprot_ids": ";".join(profile.get("uniprot_ids") or []),
            "mapping_status": status,
            "mapping_method": method,
            "msu_gene_ids": ";".join(sorted(genes)),
        }
        audit.append(row)

        if status != "mapped":
            unresolved.append(row)
            continue

        gene = next(iter(genes))
        mapped.append((profile, gene, method))
        write_cb(profile, cb_dir / f"{profile['matrix_id']}.cb")

    audit_fields = [
        "collection", "matrix_id", "jaspar_tf_name", "species", "uniprot_ids",
        "mapping_status", "mapping_method", "msu_gene_ids",
    ]
    with (output_dir / "mapping_audit.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=audit_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(audit)

    with (output_dir / "unresolved_symbol_map.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=audit_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(unresolved)

    motif_ids = sorted({profile["matrix_id"] for profile, _, _ in mapped})
    tf_ids = sorted({gene for _, gene, _ in mapped})

    with (output_dir / f"Rice_JASPAR2026_{collection}_MSU7_motifs_list.txt").open("w") as handle:
        if motif_ids:
            handle.write("\n".join(motif_ids) + "\n")
    with (output_dir / f"Rice_JASPAR2026_{collection}_MSU7_TF_list.txt").open("w") as handle:
        if tf_ids:
            handle.write("\n".join(tf_ids) + "\n")

    annotation_fields = [
        "#motif_id", "motif_name", "motif_description", "source_name",
        "source_version", "gene_name", "motif_similarity_qvalue",
        "similar_motif_id", "similar_motif_description", "orthologous_identity",
        "orthologous_gene_name", "orthologous_species", "description",
    ]
    annotation_file = output_dir / f"rice_JASPAR2026_{collection}_MSU7_motif.tbl"
    with annotation_file.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=annotation_fields, delimiter="\t")
        writer.writeheader()
        for profile, gene, method in sorted(mapped, key=lambda x: (x[0]["matrix_id"], x[1])):
            pubmed = ",".join(str(x) for x in (profile.get("pubmed_ids") or [])) or "None"
            description = (
                f"JASPAR 2026 {collection}; type={profile.get('type', '')}; "
                f"source={profile.get('source', '')}; PubMed={pubmed}; MSU_mapping={method}"
            )
            writer.writerow(
                {
                    "#motif_id": profile["matrix_id"],
                    "motif_name": profile.get("name", profile["matrix_id"]),
                    "motif_description": profile.get("name", ""),
                    "source_name": "JASPAR",
                    "source_version": "2026",
                    "gene_name": gene,
                    "motif_similarity_qvalue": 0,
                    "similar_motif_id": "None",
                    "similar_motif_description": "None",
                    "orthologous_identity": 1,
                    "orthologous_gene_name": profile.get("name", ""),
                    "orthologous_species": profile_species(profile),
                    "description": description,
                }
            )

    print(
        f"{collection}: 下载 {len(audit)} 个 motif；"
        f"唯一映射到 MSU7 {len(mapped)} 个 motif / {len(tf_ids)} 个 TF；"
        f"未解决 {len(unresolved)} 个。"
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--jaspar-dir", required=True, help="Step23_2A 的输出目录")
    parser.add_argument("--msu-gtf", required=True, help="MSU7 GTF 或 GTF.GZ")
    parser.add_argument(
        "--manual-map",
        help="可选人工映射表；默认使用 JASPAR 目录下 manual_symbol_to_msu.tsv",
    )
    args = parser.parse_args()

    jaspar_dir = Path(args.jaspar_dir).expanduser().resolve()
    gtf_path = Path(args.msu_gtf).expanduser().resolve()
    rap_msu_path = jaspar_dir / "original" / "RAP-MSU.txt.gz"
    manual_path = (
        Path(args.manual_map).expanduser().resolve()
        if args.manual_map
        else jaspar_dir / "manual_symbol_to_msu.tsv"
    )

    msu7_genes = read_msu7_genes(gtf_path)
    rap_msu = read_rap_msu(rap_msu_path)
    manual_map = read_manual_map(manual_path)

    print("MSU7 GTF基因数：", len(msu7_genes))
    print("RAP–MSU对照中的RAP基因数：", len(rap_msu))
    print("人工确认的基因符号数：", len(manual_map))

    for collection in COLLECTIONS:
        prepare_collection(collection, jaspar_dir, rap_msu, manual_map, msu7_genes)

    print("\n整理完成：", jaspar_dir)
    print("CORE_MSU7 可作为主结果；UNVALIDATED_MSU7 必须单独解释。")
    print("若存在 unresolved_symbol_map.tsv，请人工核对后填写：", manual_path)


if __name__ == "__main__":
    main()
