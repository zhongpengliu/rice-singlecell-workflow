"""第 19 步输入。读取第 08 步三库矩阵和第 17 步 TF 对应表，不合并证据。"""
import csv
import gzip
import json
import re
from decimal import Decimal
from typing import NamedTuple
from zipfile import ZipFile

from tf_inputs import (DATABASE, GENE_HEADER, INPUT_ERRORS, MAP_HEADER, OUTPUT as TF_DIR,
                       RAW, TABLES, require, rows)

CIS = RAW / "cisbp"
PLANT = RAW / "planttfdb"
JASPAR = RAW / "jaspar"
OUTPUT = DATABASE / "motifs"
ERRORS = INPUT_ERRORS + (ArithmeticError, TypeError)
MAP_COLUMNS = "source matrix_id width motif_id relation group_gene_count".split()
PAIR_COLUMNS = "motif_id gene_id evidence_rows sources evidence_types is_planttfdb".split()


class Evidence(NamedTuple):
    source: str
    source_row: int
    record_id: str          # 与第 17 步联查时使用 source + record_id
    source_tf_id: str
    tf_name: str
    family: str
    matrix_id: str
    evidence_type: str
    assay: str
    origin: str
    origin_record: str
    reference: str
    taxon: str


EVIDENCE_COLUMNS = (*Evidence._fields, "motif_id", "gene_id", "mapping_status", "relation_status")


def tf_mapping():
    genes = {}
    for r in rows(TF_DIR / "tf_genes.tsv", GENE_HEADER):
        gid = r["gene_id"]
        require(gid not in genes and r["is_planttfdb"] == str(int(r["planttfdb_transcripts"] != ".")),
                f"第 17 步基因重复或名单标记异常 {gid}")
        genes[gid] = r
    records = {}
    field = {"CIS-BP": "cisbp_tf_ids", "PlantTFDB": "planttfdb_transcripts", "JASPAR": "jaspar_matrices"}
    for r in rows(TF_DIR / "tf_id_map.tsv", list(MAP_HEADER)):
        key = r["source"], r["record_id"]
        gid = r["gene_id"]
        require(key not in records and (gid in genes if r["status"] == "mapped" else gid == "."),
                f"第 17 步编号重复或归属异常 {key}")
        if gid != "." and r["source"] in field:
            members = genes[gid][field[r["source"]]].split("|")
            require(r["record_id"] in members, f"第 17 步两表对应不一致 {key}")
        records[key] = r
    require(len(genes) == 2072 and len(records) == 4048, "请先复检第 17 步结果。")
    return records, genes


def numbers(values, name, counts=False):
    row = tuple(Decimal(x) for x in values)
    require(len(row) == 4 and all(x.is_finite() and x >= 0 for x in row) and sum(row) > 0,
            f"{name} 需要非负、总和为正的 A/C/G/T 四列。")
    if not counts:
        # 与第 08 步兼容。CIS-BP 部分行只有三位小数，M02602 有两个值略超过 1。
        require(max(row) <= Decimal("1.000001") and abs(sum(row) - 1) <= Decimal("0.005"),
                f"{name} 概率或行和异常。")
    return row


def cisbp(records, matrices):
    # 同一 TF 可同时有 D 和 I。逐行取标签，不把该 TF 所有关系都当成直接实验。
    types = {"D": "cisbp_direct", "I": "cisbp_inferred", "N": "cisbp_none"}
    table = "TF_Information_all_motifs_plus.txt"
    seen = set()
    with ZipFile(CIS / "Oryza_sativa_CISBP_3.10.zip") as z:
        require(z.read(table) == (CIS / table).read_bytes(), "CIS-BP plus 表与物种 ZIP 不同。")
        for path in sorted((CIS / "pwms_all_motifs").glob("*.txt")):
            mid = path.stem
            data = path.read_bytes()
            require(data == z.read("pwms_all_motifs/" + path.name), f"{mid} 与物种 ZIP 不同。")
            header, *lines = data.decode().splitlines()
            require(header.split() == ["Pos", "A", "C", "G", "T"], f"{mid} 碱基顺序异常。")
            matrix = []
            for pos, line in enumerate(lines, 1):
                i, *values = line.split()
                require(i == str(pos), f"{mid} 位置异常。")
                matrix.append(numbers(values, mid))
            matrices["CIS-BP", mid] = matrix  # 只有表头时保留空列表，不能补造概率。
    with (CIS / table).open() as f:
        reader = csv.reader(f, delimiter="\t")
        head = next(reader, [])
        require(len(head) == 28 and head[5] == head[13] == "DBID" and head[8] == "TF_Status",
                "请核对 CIS-BP 的两个 DBID 列。")
        for n, r in enumerate(reader, 1):
            tid, mid, code = r[0], r[3], r[8]
            tf = records["CIS-BP", tid]
            require(len(r) == 28 and r[7] == "Oryza_sativa" and (tid, mid) not in seen
                    and (r[5], r[6], r[9]) == (tf["source_tf_id"], tf["tf_name"], tf["family"])
                    and code in tf["cisbp_status"].split("|"), f"CIS-BP 第 {n} 条 TF 记录不符。")
            valid = mid == "." if code == "N" else ("CIS-BP", mid) in matrices
            require(valid, f"{tid} 矩阵异常 {mid}")
            seen.add((tid, mid))
            yield Evidence("CIS-BP", n, tid, r[5], r[6], r[9], mid, types[code], r[14],
                           r[15], r[13], r[19], r[7])


def planttfdb(records, matrices):
    # Osj 的同一 Matrix_id 可对应多个 TF。用基因和矩阵的组合匹配 MEME 块。
    with gzip.open(PLANT / "Osj_TF_binding_motifs.meme.gz", "rt") as f:
        header, *blocks = f.read().split("MOTIF ")
    require("ALPHABET= ACGT" in header and "strands: + -" in header, "请核对 Osj MEME 的字母表与方向。")
    models = {}
    for block in blocks:
        title, params, *body = [s for s in block.splitlines() if s.strip()]
        gid, mid = title.split()
        url = body.pop()
        width = re.search(r"letter-probability matrix: alength=\s*4\s+w=\s*(\d+)", params)
        model = re.search(r"[?&]did=([^&#]+)#bind_motif", url)
        require(width and int(width[1]) == len(body) > 0 and model and (gid, mid) not in models,
                f"Osj 的宽度、转录本或编号异常 {gid} {mid}")
        matrix = [numbers(line.split(), mid) for line in body]
        require(matrices.setdefault(("PlantTFDB", mid), matrix) == matrix,
                f"同一 Osj 编号存在不同矩阵 {mid}")
        models[gid, mid] = model[1]

    for n, r in enumerate(rows(PLANT / "Osj_TF_binding_motifs_information.txt"), 1):
        gid, mid = r["Gene_id"], r["Matrix_id"]
        tid = models.pop((gid, mid))
        tf = records["PlantTFDB", tid]
        require(r["Species"] == "Oryza sativa subsp. japonica" and tf["gene_id"] == gid
                and tf["family"] == r["Family"], f"Osj 对应关系不符 {tid} {gid}")
        origin, detail = r["Datasource"], r["Datasource_ID"]
        if detail.startswith("transfer from "):
            require(origin == "PlantTFDB", f"未知 Osj 转移来源 {origin}")
            kind = "planttfdb_transfer"
        else:
            require(origin == "PMID:25215497" and r["Method"] == "PBM", f"未知 Osj 来源 {detail}")
            kind = "planttfdb_pbm"
        yield Evidence("PlantTFDB", n, tid, gid, ".", r["Family"], mid, kind, r["Method"],
                       origin, detail, origin.removeprefix("PMID:") if origin.startswith("PMID:") else ".", r["Species"])
    require(not models, "Osj MEME 含信息表未列出的矩阵。")


def jaspar(records, matrices):
    # JASPAR 原 PFM 每种碱基一行。转为每个位置一行，再在处理脚本中按位置归一化。
    manifest = list(rows(TABLES / "08_jaspar_core.tsv"))
    require({p.stem for p in JASPAR.glob("*.json")} == {r["matrix_id"] for r in manifest},
            "请核对第 08 步的 JASPAR 文件清单。")
    for n, r in enumerate(manifest, 1):
        mid = r["matrix_id"]
        obj = json.loads((JASPAR / (mid + ".json")).read_text(), parse_float=Decimal)
        tf = records["JASPAR", mid]
        require(obj["matrix_id"] == mid and obj["collection"] == "CORE" and ("JASPAR", mid) not in matrices
                and obj["name"] == r["tf_name"] == tf["tf_name"] and obj["type"] == r["type"]
                and obj["uniprot_ids"] == [r["uniprot_id"]] == [tf["source_tf_id"]]
                and [str(s["tax_id"]) for s in obj["species"]] == [r["tax_id"]]
                and obj["source"] == r["source"], f"JASPAR 原件、清单或第 17 步记录不符 {mid}")
        pfm = obj["pfm"]
        require(set(pfm) == set("ACGT") and all(len(v) == int(r["width"]) > 0 for v in pfm.values()),
                f"{mid} 碱基列或宽度异常。")
        columns = [pfm[b] for b in "ACGT"]
        matrices["JASPAR", mid] = [numbers(v, mid, counts=True) for v in zip(*columns, strict=True)]
        kind = {"PBM": "jaspar_pbm", "DAP-seq": "jaspar_dap_seq"}[r["type"]]
        yield Evidence("JASPAR", n, mid, r["uniprot_id"], r["tf_name"], "|".join(obj["family"]) or ".",
                       mid, kind, r["type"], "CORE", ".", r["source"], r["tax_id"])
