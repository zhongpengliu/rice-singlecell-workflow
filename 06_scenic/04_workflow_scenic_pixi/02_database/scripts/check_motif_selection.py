"""第 20 步只读复检。用来源清单重建实验集合，独立计算保留范围，逐表核对并比较 MEME 原文。"""
import argparse
import csv
import re
from collections import Counter, defaultdict

from selection_inputs import (BZIP, CORE, DECISION, ERRORS, EXPERIMENT, MOTIFS, OUTPUT, PBM,
                              REVIEW, SELECTED, TABLES, TF_DIR, require)


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def compare(filename, columns, expected):
    with (OUTPUT / filename).open() as f:
        require(f.readline() == "\t".join(columns) + "\n", f"{filename} 表头有误。")
        for n, row in enumerate(expected, 1):
            require(f.readline() == "\t".join(map(str, row)) + "\n", f"{filename} 第 {n} 条不符 {row[0]}")
        require(not f.read(1), f"{filename} 有多余记录。")


def source_index():
    # 从第 08 步另存的 73 条来源及 22 个 CORE 编号辨认实验记录，不按第 20 步输出反推。
    catalog = {}
    for r in read(TABLES / "08_rice_evidence.tsv"):
        src = r["database"].split("_")[0]
        key = src, r["tf_as_reported"], r["matrix_id"]
        require(key not in catalog, f"第 08 步来源重复 {key}")
        catalog[key] = r
    core = {r["matrix_id"]: r for r in read(CORE)}
    public = {r["record_id"]: r for r in read(TF_DIR / "tf_id_map.tsv") if r["source"] == "GSE207402"}
    experiments = {}
    for r in read(BZIP):
        if r["role"] == "experiment":
            mid = r["jaspar_matrix"]
            ref = public[r["gsm"]]
            require(r["dna_cultivar"] == "Nipponbare" and r["control_gsm"] == "GSM6285577"
                    and ref["jaspar_matrix"] == mid and ref["status"] == "mapped"
                    and core[mid]["source"] == "GSE207402", f"GSE207402 样本信息冲突 {mid}")
            experiments[mid] = (r["gsm"], ref["gene_id"])

    constructs = {}
    for r in read(PBM):
        tag = r["origin_record"]
        series = r["series_id"]
        require(r["source_organism"] == "Oryza_sativa" and (series == "GSE121420") == (tag == "pTH8740")
                and series in {"GSE53348", "GSE121420"}, f"PBM 物种或研究错误 {tag}")
        constructs[tag] = (r["hk_gsm"], r["me_gsm"])
    ids = {s for pair in constructs.values() for s in pair}
    require(len(ids) == 52 and all(re.fullmatch(r"GSM\d+", i) for i in ids)
            and set(constructs) == {r["source_record"] for r in catalog.values()
                                    if r["source"] in {"Weirauch_PBM", "Lambert_PBM"}}, "PBM 样本清单不符。")
    require((len(catalog), len(core), len(experiments)) == (73, 22, 3), "第 08 或 13 步清单不全。")
    return catalog, core, experiments, constructs


def record_origin(r, catalog, core, experiments, constructs):
    src, matrix, gid = r["source"], r["matrix_id"], r["gene_id"]
    tag, ref = r["origin_record"], r["reference"]
    if src == "JASPAR":
        j = core[matrix]
        require((ref, r["assay"], r["source_tf_id"]) == (j["source"], j["type"], j["uniprot_id"]),
                f"CORE 来源不符 {matrix}")
        mode = "jaspar_source"
    else:
        tf = r["tf_name"] if src == "CIS-BP" else r["source_tf_id"]
        entry = catalog.get((src, tf, matrix))
        if entry is None:
            require(r["evidence_type"] == {"CIS-BP": "cisbp_inferred", "PlantTFDB": "planttfdb_transfer"}[src],
                    f"未列入实验清单的标签有误 {src} {matrix}")
            return None
        require((tag, ref, r["assay"]) == (entry["source_record"], entry["pubmed_as_reported"], entry["method"]),
                f"第 08 步证据不符 {src} {matrix}")
        if entry["source"] == "PMID":
            return "B", "PMID:25215497", "PBM", ".", "planttfdb_reference"
        if entry["source"] in {"Weirauch_PBM", "Lambert_PBM"}:
            study = "PMID:31133749" if entry["source"] == "Lambert_PBM" else "PMID:25215497"
            return "B", study, "PBM", "|".join(constructs[tag]), "pbm_construct"
        require(entry["source"] == "Mathelier_JASPAR" and core[tag]["cisbp_equal"] == matrix,
                f"跨库链接错误 {matrix}")
        matrix, mode = tag, "jaspar_cross_reference"

    if matrix in experiments:
        gsm, mapped = experiments[matrix]
        require(gid == mapped, f"GSE207402 基因不符 {matrix}")
        return "A", "GSE207402", "Nipponbare_DNA", gsm, mode
    if matrix == "MA2501.1":
        require(gid == "LOC_Os07g04670" and core[matrix]["source"] == "38412122", "请检查 G1 的来源。")
        return "B", "PMID:38412122", "Arabidopsis_DNA", "GSM7507493", mode
    require(core[matrix]["type"] == "PBM", f"未知实验类型 {matrix}")
    return "B", "PMID:" + core[matrix]["source"], "PBM", ".", mode


def rebuild():
    catalog, core, experiments, constructs = source_index()
    ids = {(r["source"], r["record_id"]): r for r in read(TF_DIR / "tf_id_map.tsv")}
    listed = {r["gene_id"] for (s, _), r in ids.items() if s == "PlantTFDB"}
    require(len(listed) == 1862 and sorted(listed) == (TF_DIR / "planttfdb_tfs.txt").read_text().splitlines(),
            "第 17 步 PlantTFDB 名单有误。")
    aliases = {(r["source"], r["matrix_id"]): r["motif_id"] for r in read(MOTIFS / "motif_map.tsv")}
    groups, bases = defaultdict(list), {}
    details, pending = [], []
    for r in read(MOTIFS / "tf_motif_evidence.tsv"):
        src, tid, matrix = r["source"], r["record_id"], r["matrix_id"]
        tf = ids[src, tid]
        gid = tf["gene_id"]
        mid = aliases[src, matrix] if matrix != "." else "."
        require(r["gene_id"] == gid and r["motif_id"] == mid and r["mapping_status"] == tf["status"],
                f"第 17、19 步的基因或矩阵归属不符 {tid}")
        if mid == ".":
            continue
        origin = record_origin(r, catalog, core, experiments, constructs)
        if gid == ".":
            gsm = origin[3] if origin else "."
            pending.append([src, r["source_row"], tid, r["source_tf_id"], r["tf_name"], matrix, mid,
                            r["evidence_type"], tf["status"], tf["candidate_gene_ids"], r["origin_record"],
                            r["reference"], gsm])
            continue
        key = mid, gid
        groups[key].append(r)
        if origin:
            grade, study, context, gsm, mode = origin
            require(bases.setdefault(key, (grade, context)) == (grade, context), f"实验类别冲突 {key}")
            details.append([mid, gid, grade, src, r["source_row"], tid, matrix, r["evidence_type"],
                            r["origin_record"], r["reference"], study, context, gsm, mode])
    details.sort(key=lambda row: row[:2])
    require((len(groups), len(bases), len(details), len(pending)) == (10569, 55, 60, 335),
            "来源数量或待核实记录异常。")
    compare("experimental_sources.tsv", EXPERIMENT, details)
    compare("review.tsv", REVIEW, pending)
    return groups, bases, listed


def check_pairs(groups, bases, listed):
    # 从集合差重建可补充的基因。只比较同一基因，不能因其他基因共用该矩阵而排除。
    experimental = {gid for _, gid in bases}
    fallback = listed - experimental
    keep = set(bases) | {k for k in groups if k[1] in fallback}
    decisions, selected, inputs = [], [], []
    for k in sorted(groups):
        mid, gid = k
        sources = {r["source"] for r in groups[k]}
        types = {r["evidence_type"] for r in groups[k]}
        joined = ["|".join(sorted(sources)), "|".join(sorted(types))]
        flag = int(gid in listed)
        inputs.append([mid, gid, len(groups[k]), *joined, flag])
        if k in bases:
            grade, basis = bases[k]
            why = "experimental"
        else:
            grade = "C"
            basis = {"CIS-BP": "inferred", "PlantTFDB": "transfer",
                     "CIS-BP|PlantTFDB": "inferred_and_transfer"}[joined[0]]
            why = "experiment_available" if gid in experimental else "outside_planttfdb"
            if k in keep:
                why = "planttfdb_fallback"
        row = [mid, gid, grade, basis, flag]
        if k in keep:
            selected.append(row)
        decisions.append(row + [len(groups[k]), *joined, "keep" if k in keep else "exclude", why])
    with (MOTIFS / "tf_motif_pairs.tsv").open() as f:
        actual = list(csv.reader(f, delimiter="\t"))[1:]
    require(actual == [list(map(str, row)) for row in inputs], "第 19 步配对与来源明细不符。")
    compare("pair_decisions.tsv", DECISION, decisions)
    compare("selected_pairs.tsv", SELECTED, selected)
    require(Counter(r[2] for r in selected) == {"A": 3, "B": 52, "C": 9818}
            and len(experimental) == 28 and len({g for m, g in keep}) == 771, "等级或 TF 覆盖异常。")
    return {mid for mid, gid in keep}


def check_meme(chosen):
    # 按空行拆分原始 MEME 块。选中的矩阵应逐字节保持第 19 步的数值、方向和顺序。
    text = (MOTIFS / "motifs.meme").read_bytes()
    header, *entries = text.split(b"\n\nMOTIF ")
    expected = [header]
    ids = set()
    for block in entries:
        name = block.split(b"\n", 1)[0].decode()
        require(name not in ids, f"重复的标准矩阵 {name}")
        ids.add(name)
        if name in chosen:
            expected.append(block.rstrip(b"\n"))
    require(len(ids) == 1421 and len(chosen) == 1331 and chosen <= ids, "入选矩阵的数量或原编号有误。")
    require((OUTPUT / "selected.meme").read_bytes() == b"\n\nMOTIF ".join(expected) + b"\n\n",
            "入选 MEME 的矩阵、方向、概率值或顺序不符。")


def check():
    names = {"pair_decisions.tsv", "selected_pairs.tsv", "experimental_sources.tsv", "review.tsv", "selected.meme"}
    require(OUTPUT.is_dir() and not OUTPUT.is_symlink(), f"请检查结果目录 {OUTPUT}")
    require({p.name for p in OUTPUT.iterdir()} == names and
            all(p.is_file() and not p.is_symlink() for p in OUTPUT.iterdir()), "结果缺失、多出或类型异常。")
    groups, bases, listed = rebuild()
    chosen = check_pairs(groups, bases, listed)
    check_meme(chosen)
    print("A 级 3 对，B 级 52 对，C 级补充 9,818 对。排除 696 对，另有 335 条待核实记录。")
    print("PASS  20  9,873 个配对，771 个 MSU7 基因，1,331 个标准矩阵。")


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    try:
        check()
    except ERRORS as error:
        raise SystemExit(f"FAIL  20  {error}")
