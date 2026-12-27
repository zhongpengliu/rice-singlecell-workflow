"""第 20 步输入与表头。核对第 17、19 步的 TF 编号、矩阵和证据，不执行筛选。"""
import re
from collections import Counter, defaultdict
from decimal import Decimal

from motif_inputs import (DATABASE, ERRORS, EVIDENCE_COLUMNS, MAP_COLUMNS, OUTPUT as MOTIFS,
                          PAIR_COLUMNS, TABLES, TF_DIR, require, rows, tf_mapping)

OUTPUT = DATABASE / "motif_selection"
PBM = DATABASE / "tables/20_pbm_samples.tsv"
BZIP = TABLES / "13_GSE207402_samples.tsv"
CORE = TABLES / "08_jaspar_core.tsv"

DECISION = ("motif_id gene_id grade evidence_basis is_planttfdb evidence_rows sources evidence_types "
            "decision reason").split()
SELECTED = "motif_id gene_id grade evidence_basis is_planttfdb".split()
EXPERIMENT = ("motif_id gene_id grade source source_row record_id matrix_id evidence_type "
              "origin_record reported_reference study_id dna_context geo_samples trace_basis").split()
REVIEW = ("source source_row record_id source_tf_id tf_name matrix_id motif_id evidence_type "
          "mapping_status candidate_gene_ids origin_record reported_reference geo_samples").split()


def samples():
    # PBM 是两种芯片设计。按原始构建体号追溯，不用近似的 TF 名称来匹配。
    pbm = {}
    ids = set()
    for r in rows(PBM, "origin_record series_id source_organism reported_tf hk_gsm me_gsm".split()):
        tag = r["origin_record"]
        series = "GSE121420" if tag == "pTH8740" else "GSE53348"
        require(tag not in pbm and r["series_id"] == series and r["source_organism"] == "Oryza_sativa",
                f"PBM 构建体、研究或物种异常 {tag}")
        for gsm in (r["hk_gsm"], r["me_gsm"]):
            require(re.fullmatch(r"GSM\d+", gsm) and gsm not in ids, f"PBM 样本错误或重复 {gsm}")
            ids.add(gsm)
        pbm[tag] = r["hk_gsm"] + "|" + r["me_gsm"]
    bzip = {}
    for r in rows(BZIP):
        if r["role"] == "experiment":
            require(r["dna_cultivar"] == "Nipponbare" and r["control_gsm"] == "GSM6285577",
                    f"GSE207402 材料或对照错误 {r['gsm']}")
            require(r["jaspar_matrix"] not in bzip, f"重复 GSE207402 矩阵 {r['jaspar_matrix']}")
            bzip[r["jaspar_matrix"]] = r["gsm"]
    require(len(pbm) == 26 and len(bzip) == 3, "请检查 PBM 或 GSE207402 样本清单。")
    return pbm, bzip


def read_motifs():
    # 检查第 19 步编号与位点数，保存原 MEME 文本，写出时不再舍入。
    widths, aliases = {}, {}
    for r in rows(MOTIFS / "motif_map.tsv", MAP_COLUMNS):
        key = r["source"], r["matrix_id"]
        mid = r["motif_id"]
        require(key not in aliases, f"重复的来源矩阵 {key}")
        aliases[key] = mid
        if r["relation"] == "representative":
            require(mid != "." and mid not in widths, f"标准矩阵重复 {mid}")
            widths[mid] = int(r["width"])
    text = (MOTIFS / "motifs.meme").read_text()
    head, *entries = text.split("MOTIF ")
    require(head == "MEME version 4\n\nALPHABET= ACGT\n\nstrands: + -\n\n", "第 19 步 MEME 文件头有误。")
    blocks = {}
    for entry in entries:
        mid, params, *body = entry.rstrip().splitlines()
        require(mid not in blocks and len(body) == widths[mid] > 0 and entry.endswith("\n\n")
                and params == f"letter-probability matrix: alength= 4 w= {len(body)}", f"矩阵编号或宽度异常 {mid}")
        for line in body:
            values = list(map(Decimal, line.split()))
            require(len(values) == 4 and min(values) >= 0 and sum(values) == 1, f"概率异常 {mid}")
        blocks[mid] = "MOTIF " + entry
    require(blocks.keys() == widths.keys() and len(blocks) == 1421 and len(aliases) == 1814,
            "请复检第 19 步的标准矩阵和对照表。")
    return head, blocks, aliases


def read_links(aliases):
    mapping, genes = tf_mapping()
    plant = (TF_DIR / "planttfdb_tfs.txt").read_text().splitlines()
    require(len(plant) == 1862 and plant == sorted(g for g in genes if genes[g]["is_planttfdb"] == "1"),
            "第 17 步名单与基因表不符。")
    linked, pending = defaultdict(list), []
    counts, lines = Counter(), Counter()
    for r in rows(MOTIFS / "tf_motif_evidence.tsv", list(EVIDENCE_COLUMNS)):
        src, tid, matrix = r["source"], r["record_id"], r["matrix_id"]
        lines[src] += 1
        tf = mapping[src, tid]
        gid, mid = r["gene_id"], r["motif_id"]
        expected = "." if matrix == "." else aliases[src, matrix]
        require(r["source_row"] == str(lines[src]) and mid == expected and gid == tf["gene_id"]
                and r["mapping_status"] == tf["status"], f"第 17、19 步的来源或编号冲突 {src} {tid} {matrix}")
        if src == "CIS-BP":
            code = {"cisbp_none": "N", "cisbp_inferred": "I", "cisbp_direct": "D"}[r["evidence_type"]]
            require(code in tf["cisbp_status"].split("|") and r["source_tf_id"] == tf["source_tf_id"]
                    and (code == "N") == (matrix == "."), f"CIS-BP 标签或原始编号异常 {tid}")
        elif src == "PlantTFDB":
            transfer = r["origin_record"].startswith("transfer from ")
            expected_kind = "planttfdb_transfer" if transfer else "planttfdb_pbm"
            require(r["evidence_type"] == expected_kind and r["source_tf_id"] == gid,
                    f"PlantTFDB 证据或基因异常 {tid}")
        else:
            expected_kind = {"PBM": "jaspar_pbm", "DAP-seq": "jaspar_dap_seq"}[r["assay"]]
            require(src == "JASPAR" and r["evidence_type"] == expected_kind and tid == matrix,
                    f"JASPAR 版本或类型异常 {tid}")
        if matrix == ".":
            state = "no_motif"
        elif mid == ".":
            state = "empty_matrix"
        elif gid == ".":
            state = "unmapped_tf"
            pending.append((r, tf["candidate_gene_ids"]))
        else:
            state = "linked"
            linked[mid, gid].append(r)
        require(state == r["relation_status"], f"来源记录状态错误 {src} {tid} {matrix}")
        counts[state] += 1
    require(counts == {"no_motif": 750, "empty_matrix": 3087, "unmapped_tf": 335, "linked": 10814},
            "第 19 步证据行数异常。")

    pairs = {}
    for r in rows(MOTIFS / "tf_motif_pairs.tsv", PAIR_COLUMNS):
        key = r["motif_id"], r["gene_id"]
        items = linked.get(key, [])
        require(key not in pairs and items and len(items) == int(r["evidence_rows"])
                and r["is_planttfdb"] == genes[key[1]]["is_planttfdb"]
                and r["sources"] == "|".join(sorted({x["source"] for x in items}))
                and r["evidence_types"] == "|".join(sorted({x["evidence_type"] for x in items})),
                f"第 19 步配对与明细不符 {key}")
        pairs[key] = r
    require(pairs.keys() == linked.keys() and len(pairs) == 10569, "第 19 步配对不完整。")
    return pairs, linked, pending
