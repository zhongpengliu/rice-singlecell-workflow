"""第 19 步只读复检。重读三库原件，用分数核对概率、方向、来源证据和 MSU7 配对。"""
import argparse
import csv
import gzip
import json
import re
from collections import Counter, defaultdict
from fractions import Fraction
from zipfile import ZipFile

from motif_inputs import (CIS, ERRORS, EVIDENCE_COLUMNS, JASPAR, MAP_COLUMNS, OUTPUT, PAIR_COLUMNS,
                          PLANT, TABLES, TF_DIR, require)

MEME_HEADER = "MEME version 4\n\nALPHABET= ACGT\n\nstrands: + -\n\n"


def records(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def original_matrices():
    # CIS-BP 从物种 ZIP 复算。直接核对解压后的副本，防止只改了其中一份。
    values, evidence = {}, []
    with ZipFile(CIS / "Oryza_sativa_CISBP_3.10.zip") as package:
        names = {p for p in package.namelist() if re.fullmatch(r"pwms_all_motifs/M\d+_3\.10\.txt", p)}
        files = {p.relative_to(CIS).as_posix() for p in (CIS / "pwms_all_motifs").glob("*.txt")}
        require(names == files and len(names) == 1533, "CIS-BP 矩阵目录异常。")
        for name in sorted(names):
            data = package.read(name)
            require(data == (CIS / name).read_bytes(), f"矩阵与原包不符 {name}")
            header, *lines = data.decode().splitlines()
            require(header.split() == ["Pos", "A", "C", "G", "T"], f"列顺序不符 {name}")
            matrix = [line.split() for line in lines]
            require(all(r[0] == str(i) for i, r in enumerate(matrix, 1)), f"位置异常 {name}")
            mid = name.split("/")[1].removesuffix(".txt")
            values["CIS-BP", mid] = [r[1:] for r in matrix]
        name = "TF_Information_all_motifs_plus.txt"
        data = package.read(name)
        require(data == (CIS / name).read_bytes(), "CIS-BP plus 表与原包不符。")
        for i, line in enumerate(data.decode().splitlines()[1:], 1):
            r = line.split("\t")
            kind = {"D": "direct", "I": "inferred", "N": "none"}[r[8]]
            evidence.append(("CIS-BP", i, r[0], r[5], r[6], r[9], r[3], "cisbp_" + kind,
                             r[14], r[15], r[13], r[19], r[7]))

    # 按 Osj 信息表逐条检查对应的 MEME 记录，包括重复的 Matrix_id。
    with gzip.open(PLANT / "Osj_TF_binding_motifs.meme.gz", "rt") as f:
        head, *blocks = re.split(r"^MOTIF\s+", f.read(), flags=re.M)
    require("ALPHABET= ACGT" in head and "strands: + -" in head, "Osj MEME 文件头有误。")
    info = records(PLANT / "Osj_TF_binding_motifs_information.txt")
    for i, (r, block) in enumerate(zip(info, blocks, strict=True), 1):
        gid, mid = r["Gene_id"], r["Matrix_id"]
        lines = block.strip().splitlines()
        require(lines[0].split() == [gid, mid] and "alength= 4" in lines[2], f"Osj 编号或字母表异常 {mid}")
        matrix = [s.split() for s in lines[3:-1] if s.strip()]
        require(int(lines[2].split("w=")[1].split()[0]) == len(matrix) > 0
                and values.setdefault(("PlantTFDB", mid), matrix) == matrix, f"Osj 矩阵异常 {mid}")
        tid = lines[-1].split("did=")[1].split("#")[0]
        src = r["Datasource"]
        ref = src.split(":")[1] if src.startswith("PMID:") else "."
        kind = "planttfdb_pbm" if ref == "25215497" else "planttfdb_transfer"
        require((kind == "planttfdb_transfer") == r["Datasource_ID"].startswith("transfer from "),
                f"Osj 证据异常 {mid}")
        evidence.append(("PlantTFDB", i, tid, gid, ".", r["Family"], mid, kind, r["Method"],
                         src, r["Datasource_ID"], ref, r["Species"]))

    manifest = records(TABLES / "08_jaspar_core.tsv")
    require({p.stem for p in JASPAR.glob("*.json")} == {r["matrix_id"] for r in manifest},
            "JASPAR 原件与清单不一致。")
    for i, r in enumerate(manifest, 1):
        mid = r["matrix_id"]
        obj = json.loads((JASPAR / (mid + ".json")).read_text(), parse_float=str)
        require(obj["matrix_id"] == mid and obj["name"] == r["tf_name"] and obj["type"] == r["type"]
                and obj["uniprot_ids"] == [r["uniprot_id"]] and obj["source"] == r["source"]
                and obj["collection"] == "CORE" and [str(s["tax_id"]) for s in obj["species"]] == [r["tax_id"]],
                f"JASPAR 来源不符 {mid}")
        width = int(r["width"])
        pfm = obj["pfm"]
        require(sorted(pfm) == list("ACGT") and all(len(v) == width > 0 for v in pfm.values()),
                f"JASPAR 位点数不符 {mid}")
        values["JASPAR", mid] = [[pfm[b][j] for b in "ACGT"] for j in range(width)]
        kind = "jaspar_" + obj["type"].lower().replace("-", "_")
        evidence.append(("JASPAR", i, mid, r["uniprot_id"], obj["name"], "|".join(obj["family"]) or ".",
                         mid, kind, obj["type"], obj["collection"], ".", obj["source"], r["tax_id"]))
    require(len(values) == 1814 and len(evidence) == 14986, "原矩阵或来源条数异常。")
    return values, evidence


def reverse(key):
    return tuple((t, g, c, a) for a, c, g, t in reversed(key))


def compare_motifs(values):
    # 使用精确分数作除法。取正反两个方向中较小的元组为分组键，与处理脚本的逐项查找独立。
    groups, keys, normalized = defaultdict(list), {}, {}
    for src, matrix in values.items():
        if not matrix:
            continue
        rows = []
        for r in matrix:
            v = list(map(Fraction, r))
            require(len(v) == 4 and min(v) >= 0 and sum(v) > 0, f"原矩阵异常 {src}")
            rows.append([n / sum(v) for n in v])
        normalized[src] = rows
        key = tuple(tuple(round(p * 10**8) for p in row) for row in rows)
        keys[src] = key
        groups[min(key, reverse(key))].append(src)
    require(len(keys) == 1578 and len(groups) == 1421 and sum(len(k) for k in groups) == 17604,
            "数值矩阵、位点或正反向归组数异常。")

    labels = {src: (".", "empty") for src in values if src not in keys}
    with (OUTPUT / "motifs.meme").open() as f:
        require(f.read(len(MEME_HEADER)) == MEME_HEADER, "MEME 文件头异常。")
        for members in sorted(groups.values(), key=min):
            first = min(members)
            name = re.sub(r"\.", "_", first[0].replace("-", "") + "_" + first[1])
            for src in members:
                direction = "same" if keys[src] == keys[first] else "reverse_complement"
                labels[src] = (name, "representative" if src == first else direction)
            rows = normalized[first]
            require(f.readline() == f"MOTIF {name}\n" and
                    f.readline() == f"letter-probability matrix: alength= 4 w= {len(rows)}\n",
                    f"MEME 矩阵名、宽度或顺序不符 {name}")
            for i, row in enumerate(rows, 1):
                line = f.readline()
                require(re.fullmatch(r"[01]\.\d{14}( [01]\.\d{14}){3}\n", line), f"概率格式不符 {name} 第 {i} 行")
                observed = [Fraction(v) for v in line.split()]
                units = [round(x * 10**14) for x in row]
                top = row.index(max(row))
                units[top] = 10**14 - sum(v for j, v in enumerate(units) if j != top)
                require([x * 10**14 for x in observed] == units and sum(observed) == 1
                        and all((x > 0) == (y > 0) for x, y in zip(observed, row))
                        and tuple(round(x * 10**8) for x in observed) == keys[first][i - 1],
                        f"概率数值或方向不符 {name} 第 {i} 行")
            require(f.readline() == "\n", f"矩阵分隔异常 {name}")
        require(not f.read(1), "MEME 含多余记录。")
    return labels


def compare_table(name, fields, expected):
    with (OUTPUT / name).open() as f:
        require(f.readline() == "\t".join(fields) + "\n", f"{name} 表头不符。")
        for i, row in enumerate(expected, 1):
            require(f.readline() == "\t".join(map(str, row)) + "\n", f"{name} 第 {i} 条不符 {row[0]}")
        require(not f.read(1), f"{name} 有多余记录。")


def compare_links(evidence, labels):
    # 从第 17 步基因汇总表反查来源编号，再与编号表的状态交叉核对。
    genes = records(TF_DIR / "tf_genes.tsv")
    reverse_map = {}
    fields = {"CIS-BP": "cisbp_tf_ids", "PlantTFDB": "planttfdb_transcripts", "JASPAR": "jaspar_matrices"}
    for gene in genes:
        for source, field in fields.items():
            for tid in gene[field].split("|"):
                if tid != ".":
                    require((source, tid) not in reverse_map, f"第 17 步同一来源有多个基因 {tid}")
                    reverse_map[source, tid] = gene["gene_id"]
    plant = {g for (s, t), g in reverse_map.items() if s == "PlantTFDB"}
    require(len(plant) == 1862 and len(genes) == 2072
            and plant == {r["gene_id"] for r in genes if r["is_planttfdb"] == "1"},
            "第 17 步 PlantTFDB 名单异常。")
    ids = {(r["source"], r["record_id"]): r for r in records(TF_DIR / "tf_id_map.tsv")}
    require(len(ids) == 4048, "第 17 步来源记录不全。")
    expected, pairs = [], defaultdict(list)
    for row in evidence:
        source, _, tid, raw_id, name, family, mid, kind = row[:8]
        tf = ids[source, tid]
        gene = reverse_map.get((source, tid), ".")
        require(tf["gene_id"] == gene and (tf["status"] == "mapped") == (gene != "."),
                f"第 17 步基因或归属状态异常 {tid}")
        if source == "PlantTFDB":
            require(gene == raw_id and tf["family"] == family, f"Osj 对应关系异常 {tid}")
        else:
            require((tf["source_tf_id"], tf["tf_name"]) == (raw_id, name), f"TF 原编号或名称异常 {tid}")
        motif = "." if mid == "." else labels[source, mid][0]
        if mid == ".":
            state = "no_motif"
        elif motif == ".":
            state = "empty_matrix"
        elif gene == ".":
            state = "unmapped_tf"
        else:
            state = "linked"
            pairs[motif, gene].append((source, kind))
        expected.append((*row, motif, gene, tf["status"], state))
    compare_table("tf_motif_evidence.tsv", EVIDENCE_COLUMNS, expected)
    require(Counter(r[-1] for r in expected) == {"linked": 10814, "unmapped_tf": 335,
                                                "empty_matrix": 3087, "no_motif": 750},
            "来源状态统计异常。")
    summary = []
    for (motif, gene), items in sorted(pairs.items()):
        sources, kinds = zip(*items)
        summary.append((motif, gene, len(items), "|".join(sorted(set(sources))),
                        "|".join(sorted(set(kinds))), int(gene in plant)))
    compare_table("tf_motif_pairs.tsv", PAIR_COLUMNS, summary)
    counts = Counter(m for m, g in pairs)
    require((len(counts), len({g for m, g in pairs}), len(pairs), sum(map(len, pairs.values())))
            == (1417, 797, 10569, 10814), "TF 配对统计异常。")
    return counts


def check():
    files = {"motifs.meme", "motif_map.tsv", "tf_motif_evidence.tsv", "tf_motif_pairs.tsv"}
    require(OUTPUT.is_dir() and not OUTPUT.is_symlink(), f"请检查结果目录 {OUTPUT}")
    require({p.name for p in OUTPUT.iterdir()} == files and
            all(p.is_file() and not p.is_symlink() for p in OUTPUT.iterdir()), "结果文件缺失、多出或类型异常。")
    values, evidence = original_matrices()
    labels = compare_motifs(values)
    counts = compare_links(evidence, labels)
    expected = []
    for src in sorted(values):
        name, role = labels[src]
        expected.append((*src, len(values[src]), name, role, counts[name] if name != "." else "."))
    compare_table("motif_map.tsv", MAP_COLUMNS, expected)
    totals = Counter(role for name, role in labels.values())
    require(totals == {"representative": 1421, "same": 85, "reverse_complement": 72, "empty": 236},
            f"来源矩阵归组统计异常 {totals}")
    print("1,578 个数值矩阵，85 个同向重复，72 个反向互补重复，另有 236 个空矩阵。")
    print("PASS  19  1,421 个标准 motif，14,986 条来源记录，10,569 个不同配对，797 个 MSU7 基因。")


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    try:
        check()
    except ERRORS as error:
        raise SystemExit(f"FAIL  19  {error}")
