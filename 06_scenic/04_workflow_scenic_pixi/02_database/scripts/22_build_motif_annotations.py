"""第 22 步。按第 20 步入选配对和第 21 步编号生成 pySCENIC 主表与实验来源子表。"""
import argparse
import csv
import re
import subprocess
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from selection_inputs import DATABASE, DECISION, ERRORS, OUTPUT as INPUT, SELECTED, require, rows

MOTIFS = DATABASE / "clusterbuster/motifs.txt"
OUTPUT = DATABASE / "motif_annotations"
GRADES = {"Nipponbare_DNA": "A", "PBM": "B", "Arabidopsis_DNA": "B",
          "inferred": "C", "transfer": "C", "inferred_and_transfer": "C"}
HEADER = ["#motif_id", "gene_name", "motif_similarity_qvalue", "orthologous_identity", "description"]


def annotations():
    # 按矩阵和基因共同查找。一个矩阵可以对应多个 TF，各自保留原等级。
    selected = list(rows(INPUT / "selected_pairs.tsv", SELECTED))
    kept = [r for r in rows(INPUT / "pair_decisions.tsv", DECISION) if r["decision"] == "keep"]
    keys = [(r["motif_id"], r["gene_id"]) for r in selected]
    require(len(kept) == len(keys) == 9873 and keys == sorted(set(keys)),
            "第 20 步配对缺失、重复或顺序有误。")
    names = MOTIFS.read_text().splitlines()
    require(len(names) == 1331 and names == sorted({m for m, g in keys}),
            "第 21 步 motifs.txt 与入选矩阵不一致。")
    require(len({g for m, g in keys}) == 771 and Counter(r["grade"] for r in selected)
            == {"A": 3, "B": 52, "C": 9818}, "请复检第 20 步基因和证据等级。")

    main, experimental = [], []
    for pair, decision in zip(selected, kept):
        mid, gene = pair["motif_id"], pair["gene_id"]
        require(all(pair[k] == decision[k] for k in SELECTED),
                f"第 20 步入选表与决策表不一致 {mid} {gene}")
        require(re.fullmatch(r"[A-Za-z0-9_]+", mid) and re.fullmatch(r"LOC_Os[0-9]{2}g[0-9]{5}", gene),
                f"矩阵或 MSU7 基因编号有误 {mid} {gene}")
        grade = pair["grade"]
        require(grade == GRADES.get(pair["evidence_basis"]) and pair["is_planttfdb"] in {"0", "1"}
                and decision["sources"] and decision["evidence_types"], f"缺少来源或证据类型异常 {mid} {gene}")
        lab = grade in {"A", "B"}
        reason = "experimental" if lab else "planttfdb_fallback"
        require(decision["reason"] == reason and (lab or pair["is_planttfdb"] == "1"),
                f"保留原因与等级不符 {mid} {gene}")

        # 两个数值是读入兼容值，没有测量相似性 q 值和同源一致性。证据由文字和分表表达。
        description = (f"grade={grade} basis={pair['evidence_basis']} sources={decision['sources']} "
                       f"evidence={decision['evidence_types']} metrics=compatibility_only")
        row = [mid, gene, "0.0", "1.0", description]
        main.append(row)
        if lab:
            experimental.append(row)
    return main, experimental


def write_table(path, data):
    with path.open("x", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(HEADER)
        writer.writerows(data)


def main():
    require(not OUTPUT.exists() and not OUTPUT.is_symlink(),
            f"{OUTPUT} 已存在，停止。请单独运行 check_motif_annotations.py。")
    selected, experimental = annotations()
    # 两表写齐后一起移入，避免中断产生半套结果或并发覆盖。
    with TemporaryDirectory(dir=DATABASE, prefix=".motif-annotations-") as tmp:
        folder = Path(tmp) / "motif_annotations"
        folder.mkdir()
        write_table(folder / "motif_annotations.tbl", selected)
        write_table(folder / "motif_annotations_experimental.tbl", experimental)
        subprocess.run(["mv", "-nT", folder, OUTPUT], check=True)
        require(not folder.exists(), f"{OUTPUT} 已存在，未覆盖。")
    print(f"请检查 {OUTPUT}，再单独运行 check_motif_annotations.py。")
    print(f"PASS  22  主表 {len(selected):,} 对，实验来源表 {len(experimental)} 对。")


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    try:
        main()
    except ERRORS + (subprocess.CalledProcessError,) as error:
        raise SystemExit(f"FAIL  22  {error}")
