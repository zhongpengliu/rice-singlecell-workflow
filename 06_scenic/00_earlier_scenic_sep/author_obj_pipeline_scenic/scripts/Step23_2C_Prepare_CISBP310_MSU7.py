#!/usr/bin/env python3
"""把 CIS-BP 3.10 水稻物种包整理成 MSU7/pySCENIC motif 输入。

输入：
  1. CIS-BP Species Archive 解压目录；
  2. MSU7 GTF；
  3. RAP–MSU 官方对应表；
  4. 可选的人工核对映射表。

输出三套彼此独立的参考输入：
  direct_MSU7   只含 CIS-BP TF_Status=D；
  inferred_MSU7 只含 TF_Status=I；
  all_MSU7      direct + inferred。

脚本不会根据基因符号猜测 MSU7 locus。无法唯一映射的记录写入审计表。
"""

import argparse
import csv
import gzip
import re
from collections import defaultdict
from pathlib import Path


MSU_PATTERN = re.compile(r"LOC[-_]Os\d{2}g\d+(?:\.\d+)?", re.IGNORECASE)
RAP_PATTERN = re.compile(r"(?:OS|Os)\d{2}G\d{7}(?:-\d+)?", re.IGNORECASE)


def normalize_msu(value):
    match = MSU_PATTERN.search(value or "")
    if match is None:
        return None
    gene = match.group(0).replace("LOC_", "LOC-", 1)
    gene = re.sub(r"\.\d+$", "", gene)
    return "LOC-Os" + gene.split("Os", 1)[1]


def normalize_rap(value):
    match = RAP_PATTERN.search(value or "")
    if match is None:
        return None
    gene = re.sub(r"-\d+$", "", match.group(0))
    digits = re.sub(r"[^0-9]", "", gene)
    if len(digits) != 9:
        return None
    return f"Os{digits[:2]}g{digits[2:]}"


def open_text(path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def read_msu7_genes(gtf_path):
    genes = set()
    pattern = re.compile(r'gene_id[ ="]+([^";\s]+)')
    with open_text(gtf_path) as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            match = pattern.search(fields[8])
            if match:
                gene = normalize_msu(match.group(1))
                if gene:
                    genes.add(gene)
    if not genes:
        raise ValueError(f"没有从 MSU7 GTF 读取到 LOC_Os 基因：{gtf_path}")
    return genes


def read_rap_msu(path):
    mapping = defaultdict(set)
    with open_text(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if not fields:
                continue
            rap = normalize_rap(fields[0])
            if rap is None:
                continue
            for field in fields[1:]:
                for item in field.split(","):
                    msu = normalize_msu(item.strip())
                    if msu:
                        mapping[rap].add(msu)
    if not mapping:
        raise ValueError(f"RAP–MSU 对照表为空：{path}")
    return mapping


def read_manual_map(path):
    """允许用 TF_ID、TF_Name 或 DBID 作为 source_id；只接受显式 MSU7 ID。"""
    mapping = defaultdict(set)
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["source_id", "msu_gene_id", "evidence", "note"])
        return mapping

    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"source_id", "msu_gene_id"}
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise ValueError(f"人工映射表缺少字段 {sorted(required)}：{path}")
        for row in reader:
            source = row["source_id"].strip().casefold()
            msu = normalize_msu(row["msu_gene_id"].strip())
            if source and msu:
                mapping[source].add(msu)
    return mapping


def header_index(header, name, occurrence=1):
    indices = [i for i, value in enumerate(header) if value == name]
    if len(indices) < occurrence:
        raise ValueError(f"CIS-BP 表缺少第 {occurrence} 个 {name} 字段")
    return indices[occurrence - 1]


def read_cisbp_table(path):
    """使用列位置读取，避免 CIS-BP 表中重复的 DBID 列名被覆盖。"""
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        idx = {
            "tf_id": header_index(header, "TF_ID"),
            "motif_id": header_index(header, "Motif_ID"),
            "dbid": header_index(header, "DBID", 1),
            "tf_name": header_index(header, "TF_Name"),
            "species": header_index(header, "TF_Species"),
            "status": header_index(header, "TF_Status"),
            "family": header_index(header, "Family_Name"),
            "motif_type": header_index(header, "Motif_Type"),
            "source_type": header_index(header, "MSource_Type"),
            "source_author": header_index(header, "MSource_Author"),
            "source_year": header_index(header, "MSource_Year"),
            "pmid": header_index(header, "PMID"),
        }
        for line_no, fields in enumerate(reader, start=2):
            if len(fields) < len(header):
                fields += [""] * (len(header) - len(fields))
            row = {key: fields[position].strip() for key, position in idx.items()}
            row["line_no"] = line_no
            yield row


def map_tf(row, rap_msu, manual_map, msu7_genes):
    identifiers = [row["tf_name"], row["dbid"], row["tf_id"]]

    direct = {normalize_msu(value) for value in identifiers}
    direct.discard(None)
    if direct:
        genes = direct
        method = "CIS-BP identifier contains MSU locus"
    else:
        rap_ids = {normalize_rap(value) for value in identifiers}
        rap_ids.discard(None)
        genes = set()
        for rap in rap_ids:
            genes.update(rap_msu.get(rap, set()))
        method = "official RAP-MSU mapping" if genes else "manual map"
        if not genes:
            for value in identifiers:
                genes.update(manual_map.get(value.casefold(), set()))

    if not genes:
        return "unresolved", method, set()
    if len(genes) > 1:
        return "ambiguous", method, genes

    gene = next(iter(genes))
    if gene not in msu7_genes:
        return "not_in_msu7_gtf", method, genes
    return "mapped", method, genes


def numeric(values):
    try:
        return [float(value) for value in values]
    except ValueError:
        return None


def parse_pwm(path):
    """兼容 CIS-BP 常见的 position×ACGT 与 A/C/G/T×position 两种文本格式。"""
    lines = []
    with path.open(encoding="utf-8-sig") as handle:
        for raw in handle:
            line = raw.strip()
            if line and not line.startswith("#"):
                lines.append(re.split(r"\s+", line))
    if not lines:
        raise ValueError(f"PWM 文件为空：{path}")

    # 格式一：Pos A C G T，后续每行是 position + 四个数。
    for start, tokens in enumerate(lines):
        upper = [x.upper() for x in tokens]
        if all(base in upper for base in "ACGT"):
            base_idx = [upper.index(base) for base in "ACGT"]
            matrix = []
            for row in lines[start + 1:]:
                if len(row) <= max(base_idx):
                    continue
                vals = numeric([row[i] for i in base_idx])
                if vals is not None:
                    matrix.append(vals)
            if matrix:
                return matrix

    # 格式二：四行分别以 A、C、G、T 开头。
    by_base = {}
    for row in lines:
        base = row[0].upper().rstrip(":")
        if base in "ACGT":
            vals = numeric([x.strip("[](),") for x in row[1:] if x.strip("[](),")])
            if vals:
                by_base[base] = vals
    if set(by_base) == set("ACGT"):
        lengths = {len(by_base[base]) for base in "ACGT"}
        if len(lengths) == 1:
            width = next(iter(lengths))
            return [[by_base[base][position] for base in "ACGT"] for position in range(width)]

    raise ValueError(f"无法识别 CIS-BP PWM 格式：{path}")


def find_pwm(pwm_dir, motif_id):
    exact = [pwm_dir / f"{motif_id}.txt", pwm_dir / f"{motif_id}.pwm"]
    for path in exact:
        if path.is_file():
            return path
    candidates = sorted(pwm_dir.glob(f"{motif_id}*"))
    files = [path for path in candidates if path.is_file()]
    if len(files) == 1:
        return files[0]
    if not files:
        return None
    raise ValueError(f"motif {motif_id} 匹配多个 PWM 文件：{files}")


def namespaced_motif(motif_id):
    return "CISBP_" + re.sub(r"[^A-Za-z0-9_.-]", "_", motif_id)


def write_set(name, records, matrices, output_root):
    outdir = output_root / name
    cb_dir = outdir / "motifs_cb_format"
    cb_dir.mkdir(parents=True, exist_ok=True)

    motif_ids = sorted({record["output_motif_id"] for record in records})
    tf_ids = sorted({record["msu_gene_id"] for record in records})

    for motif_id in motif_ids:
        matrix = matrices[motif_id]
        with (cb_dir / f"{motif_id}.cb").open("w") as handle:
            handle.write(f">{motif_id}\n")
            for position in matrix:
                handle.write("\t".join(f"{value:.8g}" for value in position) + "\n")

    (outdir / "motifs_list.txt").write_text("\n".join(motif_ids) + "\n")
    (outdir / "TF_list.txt").write_text("\n".join(tf_ids) + "\n")

    fields = [
        "#motif_id", "motif_name", "motif_description", "source_name",
        "source_version", "gene_name", "motif_similarity_qvalue",
        "similar_motif_id", "similar_motif_description", "orthologous_identity",
        "orthologous_gene_name", "orthologous_species", "description",
    ]
    with (outdir / "motif_annotations.tbl").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for record in sorted(records, key=lambda x: (x["output_motif_id"], x["msu_gene_id"])):
            direct = record["status"] == "D"
            writer.writerow({
                "#motif_id": record["output_motif_id"],
                "motif_name": record["source_motif_id"],
                "motif_description": record["family"],
                "source_name": "CIS-BP",
                "source_version": "3.10",
                "gene_name": record["msu_gene_id"],
                "motif_similarity_qvalue": 0,
                "similar_motif_id": "None",
                "similar_motif_description": "None",
                "orthologous_identity": 1 if direct else 0,
                "orthologous_gene_name": record["tf_name"],
                "orthologous_species": record["species"],
                "description": (
                    f"CIS-BP 3.10; TF_Status={record['status']}; "
                    f"Motif_Type={record['motif_type']}; source={record['source_type']}; "
                    f"author={record['source_author']}; year={record['source_year']}; "
                    f"PMID={record['pmid']}; MSU_mapping={record['mapping_method']}"
                ),
            })

    print(f"{name}: {len(motif_ids)} motifs; {len(tf_ids)} MSU7 TFs; {len(records)} motif-TF pairs")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cisbp-original-dir", required=True)
    parser.add_argument("--msu-gtf", required=True)
    parser.add_argument("--rap-msu", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--manual-map")
    args = parser.parse_args()

    original = Path(args.cisbp_original_dir).expanduser().resolve()
    info = original / "TF_Information_all_motifs_plus.txt"
    pwm_dir = original / "pwms_all_motifs"
    gtf = Path(args.msu_gtf).expanduser().resolve()
    rap_msu_path = Path(args.rap_msu).expanduser().resolve()
    outdir = Path(args.outdir).expanduser().resolve()
    manual = (
        Path(args.manual_map).expanduser().resolve()
        if args.manual_map
        else outdir / "manual_cisbp_to_msu7.tsv"
    )

    for path in (info, pwm_dir, gtf, rap_msu_path):
        if not path.exists():
            raise FileNotFoundError(path)

    msu7_genes = read_msu7_genes(gtf)
    rap_msu = read_rap_msu(rap_msu_path)
    manual_map = read_manual_map(manual)

    audit = []
    records_by_pair = {}
    matrices = {}
    pwm_errors = []

    for row in read_cisbp_table(info):
        if row["motif_id"] in {"", ".", "NULL"} or row["status"] not in {"D", "I"}:
            continue
        status, method, genes = map_tf(row, rap_msu, manual_map, msu7_genes)
        audit_row = dict(row)
        audit_row.update({
            "mapping_status": status,
            "mapping_method": method,
            "msu_gene_ids": ";".join(sorted(genes)),
        })
        audit.append(audit_row)
        if status != "mapped":
            continue

        source_motif_id = row["motif_id"]
        output_motif_id = namespaced_motif(source_motif_id)
        if output_motif_id not in matrices:
            pwm = find_pwm(pwm_dir, source_motif_id)
            if pwm is None:
                pwm_errors.append((source_motif_id, "missing"))
                continue
            try:
                matrices[output_motif_id] = parse_pwm(pwm)
            except ValueError as exc:
                pwm_errors.append((source_motif_id, str(exc)))
                continue

        gene = next(iter(genes))
        record = dict(row)
        record.update({
            "source_motif_id": source_motif_id,
            "output_motif_id": output_motif_id,
            "msu_gene_id": gene,
            "mapping_method": method,
        })
        records_by_pair[(output_motif_id, gene, row["status"])] = record

    outdir.mkdir(parents=True, exist_ok=True)
    audit_fields = list(audit[0]) if audit else [
        "tf_id", "motif_id", "dbid", "tf_name", "species", "status",
        "family", "motif_type", "source_type", "source_author", "source_year",
        "pmid", "line_no", "mapping_status", "mapping_method", "msu_gene_ids",
    ]
    with (outdir / "mapping_audit.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=audit_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(audit)

    with (outdir / "pwm_errors.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["motif_id", "problem"])
        writer.writerows(pwm_errors)

    records = list(records_by_pair.values())
    direct = [record for record in records if record["status"] == "D"]
    inferred = [record for record in records if record["status"] == "I"]
    write_set("direct_MSU7", direct, matrices, outdir)
    write_set("inferred_MSU7", inferred, matrices, outdir)
    write_set("all_MSU7", records, matrices, outdir)

    unresolved = sum(row["mapping_status"] != "mapped" for row in audit)
    print(f"MSU7 GTF genes: {len(msu7_genes)}")
    print(f"CIS-BP motif rows audited: {len(audit)}; unresolved/ambiguous/not-in-GTF: {unresolved}")
    print(f"PWM problems: {len(pwm_errors)}; details: {outdir / 'pwm_errors.tsv'}")
    print(f"Manual mapping template: {manual}")


if __name__ == "__main__":
    main()
