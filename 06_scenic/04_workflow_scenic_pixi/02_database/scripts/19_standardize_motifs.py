"""第 19 步。归一化第 08 步三库矩阵，按第 17 步记录关联 TF，写入 02_database/motifs/。"""
import argparse
import csv
import subprocess
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from motif_inputs import (DATABASE, ERRORS, EVIDENCE_COLUMNS, MAP_COLUMNS, OUTPUT, PAIR_COLUMNS,
                          cisbp, jaspar, planttfdb, require, tf_mapping)

MATCH_DIGITS = 8   # 与第 08 步跨库比较一致
SAVE_DIGITS = 14   # 保留微小概率，只修正每行末位的舍入差


def normalize(values):
    total = sum(values)
    probabilities = [x / total for x in values]
    key = tuple(round(x, MATCH_DIGITS) for x in probabilities)
    row = [round(x, SAVE_DIGITS) for x in probabilities]
    largest = probabilities.index(max(probabilities))
    row[largest] += 1 - sum(row)
    require(all((x > 0) == (y > 0) for x, y in zip(values, row))
            and tuple(round(y, MATCH_DIGITS) for y in row) == key, "保存精度不足，请检查原始矩阵。")
    return key, row


def write_motifs(matrices, path):
    # 先按库名和完整矩阵号排序。每组保留第一份的方向，来源优先级不代表证据强弱。
    lookup, labels = {}, {}
    with path.open("x") as out:
        out.write("MEME version 4\n\nALPHABET= ACGT\n\nstrands: + -\n\n")
        for (source, mid), matrix in sorted(matrices.items()):
            if not matrix:
                labels[source, mid] = (".", "empty")
                continue
            key, rows = zip(*(normalize(r) for r in matrix))
            reverse = tuple(r[::-1] for r in key[::-1])  # 位点倒序，同时 A↔T、C↔G。
            if key in lookup:
                labels[source, mid] = (lookup[key], "same")
            elif reverse in lookup:
                labels[source, mid] = (lookup[reverse], "reverse_complement")
            else:
                motif = source.replace("-", "") + "_" + mid.replace(".", "_")
                labels[source, mid] = (motif, "representative")
                lookup[key] = motif
                out.write(f"MOTIF {motif}\nletter-probability matrix: alength= 4 w= {len(rows)}\n")
                for row in rows:
                    out.write(" ".join(f"{x:.{SAVE_DIGITS}f}" for x in row) + "\n")
                out.write("\n")
    require(len(set(lookup.values())) == len(lookup) == 1421, "请检查矩阵编号、数值和归组数量。")
    return labels


def table(f, columns):
    writer = csv.writer(f, delimiter="\t", lineterminator="\n")
    writer.writerow(columns)
    return writer.writerow


def link_factors(folder, evidence, labels, records, genes):
    # 明细保留全部来源行。只有矩阵有数值且已对应唯一基因的关系进入配对表。
    pairs = defaultdict(list)
    status = Counter()
    with (folder / "tf_motif_evidence.tsv").open("x") as f:
        write = table(f, EVIDENCE_COLUMNS)
        for item in evidence:
            tf = records[item.source, item.record_id]
            gid = tf["gene_id"]
            if item.matrix_id == ".":
                motif, state = ".", "no_motif"
            else:
                motif, _ = labels[item.source, item.matrix_id]
                if motif == ".":
                    state = "empty_matrix"
                elif tf["status"] != "mapped":
                    state = "unmapped_tf"
                else:
                    state = "linked"
                    pairs[motif, gid].append(item)
            write([*item, motif, gid, tf["status"], state])
            status[state] += 1

    require(status == {"linked": 10814, "unmapped_tf": 335, "empty_matrix": 3087, "no_motif": 750},
            f"请检查第 08、17 步的来源关系 {status}")
    with (folder / "tf_motif_pairs.tsv").open("x") as f:
        write = table(f, PAIR_COLUMNS)
        for (motif, gid), items in sorted(pairs.items()):
            sources = "|".join(sorted({x.source for x in items}))
            types = "|".join(sorted({x.evidence_type for x in items}))
            write([motif, gid, len(items), sources, types, genes[gid]["is_planttfdb"]])
    return pairs


def process(folder):
    records, genes = tf_mapping()
    matrices = {}
    evidence = [*cisbp(records, matrices), *planttfdb(records, matrices), *jaspar(records, matrices)]
    require(set(matrices) == {(r.source, r.matrix_id) for r in evidence if r.matrix_id != "."}
            and len(matrices) == 1814 and sum(bool(m) for m in matrices.values()) == 1578,
            "三库矩阵与来源记录不一致。")
    labels = write_motifs(matrices, folder / "motifs.meme")
    pairs = link_factors(folder, evidence, labels, records, genes)
    counts = Counter(motif for motif, gid in pairs)
    require((len(counts), len({gid for motif, gid in pairs}), len(pairs)) == (1417, 797, 10569),
            "请复检 TF–motif 关系和第 17 步编号。")
    with (folder / "motif_map.tsv").open("x") as f:
        write = table(f, MAP_COLUMNS)
        for key in sorted(matrices):
            motif, relation = labels[key]
            write([*key, len(matrices[key]), motif, relation, counts[motif] if motif != "." else "."])
    print(f"{len(evidence):,} 条来源记录，{len(pairs):,} 个不同配对。")


def main():
    require(not OUTPUT.exists() and not OUTPUT.is_symlink(), f"{OUTPUT} 已存在，停止。请运行 check_motifs.py。")
    # 四份结果全部写齐才移入目标目录。并发时也不覆盖先完成的结果。
    with TemporaryDirectory(dir=DATABASE, prefix=".motifs-") as tmp:
        folder = Path(tmp) / "motifs"
        folder.mkdir()
        process(folder)
        subprocess.run(["mv", "-nT", folder, OUTPUT], check=True)
        require(not folder.exists(), f"{OUTPUT} 已存在，未覆盖。")
    print(f"PASS  19  已写入 {OUTPUT}，请单独运行 check_motifs.py。")


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    try:
        main()
    except ERRORS + (subprocess.CalledProcessError,) as error:
        raise SystemExit(f"FAIL  19  {error}")
