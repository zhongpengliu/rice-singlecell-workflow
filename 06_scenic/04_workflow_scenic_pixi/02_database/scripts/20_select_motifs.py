"""第 20 步。按 TF 优先保留实验来源，缺少时只补 PlantTFDB 名单内的间接配对。"""
import argparse
import csv
import subprocess
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from selection_inputs import (CORE, DATABASE, DECISION, ERRORS, EXPERIMENT, OUTPUT, REVIEW, SELECTED,
                              read_links, read_motifs, require, rows, samples)


def experiment(r, group, core, pbm, bzip):
    # 只用当前 TF–motif 配对的证据。其他 TF 使用同一个矩阵时不继承等级。
    kind, ref, tag = r["evidence_type"], r["reference"], r["origin_record"]
    if kind in {"cisbp_inferred", "planttfdb_transfer"}:
        return None
    if kind == "cisbp_direct" and r["origin"] == "JASPAR":
        # CIS-BP 转录的四条 JASPAR 记录，按相同基因和矩阵追到原始研究。
        require(any(t["source"] == "JASPAR" and t["matrix_id"] == tag for t in group),
                f"CIS-BP 缺少对应 JASPAR 条目 {tag}")
        matrix, trace = tag, "jaspar_cross_reference"
    elif kind in {"jaspar_pbm", "jaspar_dap_seq"}:
        matrix, trace = r["matrix_id"], "jaspar_source"
        require(ref == core[matrix]["source"] and r["source_tf_id"] == core[matrix]["uniprot_id"],
                f"JASPAR 来源或蛋白编号变化 {matrix}")
    elif kind == "cisbp_direct" and r["assay"] == "PBM":
        if r["origin"] == "TF_Evolution" and tag == "pTH8740" and ref == "NULL":
            ref = "31133749"  # GSE121420 的两种 TB1 芯片设计。原表 NULL 在明细保留。
        else:
            require(r["origin"] == "Zoo_01" and ref == "25215497", f"未知 CIS-BP PBM 来源 {tag}")
        return "B", "PMID:" + ref, "PBM", pbm[tag], "pbm_construct"
    elif kind == "planttfdb_pbm" and ref == "25215497" and r["assay"] == "PBM":
        return "B", "PMID:" + ref, "PBM", ".", "planttfdb_reference"
    else:
        raise ValueError(f"未核对的来源 {r['source']} {r['matrix_id']}")

    publication = core[matrix]["source"]
    require(core[matrix]["type"] == r["assay"], f"JASPAR 实验类型不符 {matrix}")
    if publication == "GSE207402":
        require(r["assay"] == "DAP-seq", f"GSE207402 实验类型有误 {matrix}")
        return "A", publication, "Nipponbare_DNA", bzip[matrix], trace
    if matrix == "MA2501.1" and publication == "38412122":
        return "B", "PMID:38412122", "Arabidopsis_DNA", "GSM7507493", trace
    require(publication in {"25215497", "27931185", "31133749"} and r["assay"] == "PBM",
            f"待人工核对的 JASPAR 来源 {matrix}")
    return "B", "PMID:" + publication, "PBM", ".", trace


def grade_pairs(linked, pbm, bzip):
    core = {r["matrix_id"]: r for r in rows(CORE)}
    grades, sources = {}, []
    for key, group in sorted(linked.items()):
        direct = set()
        for r in group:
            result = experiment(r, group, core, pbm, bzip)
            if result is None:
                continue
            grade, study, context, accessions, trace = result
            direct.add((grade, context))
            sources.append([*key, grade, r["source"], r["source_row"], r["record_id"], r["matrix_id"],
                            r["evidence_type"], r["origin_record"], r["reference"], study, context,
                            accessions, trace])
        if direct:
            require(len(direct) == 1, f"实验材料不一致，请核查 {key}")
            grades[key] = direct.pop()
        else:
            kinds = {r["evidence_type"] for r in group}
            if len(kinds) == 2:
                grades[key] = "C", "inferred_and_transfer"
            elif "cisbp_inferred" in kinds:
                grades[key] = "C", "inferred"
            else:
                grades[key] = "C", "transfer"
    return grades, sources


def decide(grade, has_experiment, in_list):
    # 以 MSU7 基因为单位，不按矩阵号或整个 TF 家族替换。
    if grade in {"A", "B"}:
        return "keep", "experimental"
    if has_experiment:
        return "exclude", "experiment_available"
    if in_list:
        return "keep", "planttfdb_fallback"
    return "exclude", "outside_planttfdb"


def write_table(path, columns, data):
    with path.open("x") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(data)


def process(folder):
    head, blocks, aliases = read_motifs()
    pairs, linked, pending = read_links(aliases)
    pbm, bzip = samples()
    grades, sources = grade_pairs(linked, pbm, bzip)
    supported = {gid for (_, gid), (grade, _) in grades.items() if grade in {"A", "B"}}
    decisions, selected, review = [], [], []
    for (mid, gid), r in sorted(pairs.items()):
        grade, basis = grades[mid, gid]
        action, reason = decide(grade, gid in supported, r["is_planttfdb"] == "1")
        pair = [mid, gid, grade, basis, r["is_planttfdb"]]
        decisions.append([*pair, r["evidence_rows"], r["sources"], r["evidence_types"], action, reason])
        if action == "keep":
            selected.append(pair)

    # 有矩阵但未对应唯一基因时，只列出原编号、候选和原因，不进入配对表。
    for r, candidates in pending:
        tag = r["origin_record"]
        gsm = pbm[tag] if r["evidence_type"] == "cisbp_direct" else "."
        review.append([r["source"], r["source_row"], r["record_id"], r["source_tf_id"], r["tf_name"],
                       r["matrix_id"], r["motif_id"], r["evidence_type"], r["mapping_status"],
                       candidates, tag, r["reference"], gsm])

    chosen = {row[0] for row in selected}
    genes = {row[1] for row in selected}
    require(Counter(r[-1] for r in decisions) == {"experimental": 55, "planttfdb_fallback": 9818,
                                                  "experiment_available": 267, "outside_planttfdb": 429},
            "筛选原因分布与本批来源不符。")
    require(Counter(r[2] for r in selected) == {"A": 3, "B": 52, "C": 9818}, "保留配对的证据分级异常。")
    require(chosen <= blocks.keys() and (len(sources), len(supported), len(genes), len(chosen)) == (60, 28, 771, 1331),
            "请核对来源清单及第 17、19 步输入。")
    write_table(folder / "pair_decisions.tsv", DECISION, decisions)
    write_table(folder / "experimental_sources.tsv", EXPERIMENT, sources)
    write_table(folder / "review.tsv", REVIEW, review)
    write_table(folder / "selected_pairs.tsv", SELECTED, selected)
    with (folder / "selected.meme").open("x") as f:
        f.write(head)
        for mid, block in blocks.items():
            if mid in chosen:
                f.write(block)
    print(f"保留 {len(selected):,} 个配对，{len(genes):,} 个基因，{len(chosen):,} 个矩阵。")


def main():
    require(not OUTPUT.exists() and not OUTPUT.is_symlink(),
            f"{OUTPUT} 已存在，停止。请运行 check_motif_selection.py。")
    # 结果写齐再一次移入，防止中断或并发写入留下不完整的正式目录。
    with TemporaryDirectory(dir=DATABASE, prefix=".motif-selection-") as tmp:
        folder = Path(tmp) / "motif_selection"
        folder.mkdir()
        process(folder)
        subprocess.run(["mv", "-nT", folder, OUTPUT], check=True)
        require(not folder.exists(), f"{OUTPUT} 已存在，未覆盖。")
    print(f"PASS  20  已写入 {OUTPUT}，请单独运行 check_motif_selection.py。")


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    try:
        main()
    except ERRORS + (subprocess.CalledProcessError,) as error:
        raise SystemExit(f"FAIL  20  {error}")
