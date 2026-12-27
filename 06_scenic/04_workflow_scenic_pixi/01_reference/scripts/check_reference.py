"""只读验收。python 01_reference/scripts/check_reference.py [msu7|rap_msu|cisbp|planttfdb|jaspar]
不带参数时检查全部五组。每组应显示 PASS，原件和注释不作改写。
"""
import argparse
import csv
import gzip
import json
import math
import re
from collections import Counter
from zipfile import ZipFile

from reference_common import ARCHIVE_ERRORS, GENOME, RAW, TABLES, require

CIS_ZIP = "Oryza_sativa_CISBP_3.10.zip"
CIS_TABLE = "TF_Information_all_motifs_plus.txt"


def check_msu7(folder):
    # 查全基因组 14 条序列，序列顺序不影响比对。
    genome = {}
    chrom = None
    with gzip.open(folder / "osa1_r7.asm.fa.gz", "rb") as handle:
        for line in handle:
            if line.startswith(b">"):
                chrom = line[1:].split()[0].decode()
                require(chrom not in genome, f"FASTA 序列重复 {chrom}")
                genome[chrom] = 0
            else:
                bases = line.strip()
                if chrom is None or bases.translate(None, b"ACGTNacgtn"):
                    raise ValueError("FASTA 含异常序列或缺少序列名。")
                genome[chrom] += len(bases)
    require(genome == GENOME, "请使用 MSU7 完整基因组，序列名或长度不符。")

    genes = set()
    features = 0
    with gzip.open(folder / "osa1_r7.all_models.gff3.gz", "rt") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            require(len(fields) == 9, f"GFF3 应有 9 列，实读 {line[:60]}")
            chrom, source, kind, start, end, _, strand, _, attrs = fields
            require(source == "MSU_osa1r7", f"注释来源不符 {source}")
            require(chrom in genome and 1 <= int(start) <= int(end) <= genome[chrom],
                    f"GFF3 坐标与 FASTA 不匹配 {chrom} {start} {end}")
            features += 1
            if kind == "gene":
                match = re.search(r"(?:^|;)ID=([^;]+)", attrs)
                require(match and strand in ("+", "-"), f"gene 缺少 ID 或链方向 {attrs[:50]}")
                require(match[1] not in genes, f"gene ID 重复 {match[1]}")
                genes.add(match[1])
    n_loc = sum(g.startswith("LOC_Os") for g in genes)
    print(f"MSU7  {len(genome)} 条序列，{sum(genome.values()):,} bp，{features:,} 条注释，"
          f"{len(genes):,} 个 gene，其中 {n_loc:,} 个 LOC_Os")
    require((features, len(genes), n_loc) == (813788, 55986, 55801), "请核对 MSU7 all_models 注释版本。")
    return genes


def check_rap(folder):
    # 两列，无表头。右列可空，也可能对应多个 MSU 转录本。
    ids = set()
    loci = set()
    empty = multi = 0
    with gzip.open(folder / "RAP-MSU.txt.gz", "rt") as handle:
        for rap, msu in csv.reader(handle, delimiter="\t"):
            require(re.fullmatch(r"Os\d{2}g\d{7}", rap) and rap not in ids, f"RAP 编号异常 {rap}")
            ids.add(rap)
            if not msu:
                empty += 1
                continue
            transcripts = [item.strip() for item in msu.split(",")]
            require(all(re.fullmatch(r"LOC_Os\d{2}g\d{5}\.\d+", t) for t in transcripts),
                    f"MSU 编号异常 {msu}")
            genes = {t.split(".")[0] for t in transcripts}
            loci.update(genes)
            if len(genes) > 1:
                multi += 1
    print(f"RAP–MSU  {len(ids):,} 行，{empty:,} 行无对应编号，{multi} 行对应多个 MSU 基因")
    require((len(ids), empty, multi) == (44755, 10052, 492), "请核对 RAP-MSU.txt.gz 的来源和版本。")
    return loci


def check_probabilities(values, name, upper=1.0):
    # 官网 PWM 包含保留三位小数的行，允许舍入误差。
    numbers = [float(x) for x in values]
    require(len(numbers) == 4 and all(0 <= x <= upper for x in numbers)
            and abs(sum(numbers) - 1) <= 0.005, f"{name} 的 A/C/G/T 概率异常")


def check_cisbp(folder):
    with ZipFile(folder / CIS_ZIP) as archive:
        require(archive.testzip() is None, "CIS-BP ZIP 文件损坏。")
        table = (folder / CIS_TABLE).read_bytes()
        require(table == archive.read(CIS_TABLE), "CIS-BP plus 表与 ZIP 不一致。")
        # 这里只读 TF_Species、TF_ID 和 Motif_ID。原表第 6 和第 14 列同名 DBID，不按该列名关联。
        rows = list(csv.DictReader(table.decode("utf-8-sig").splitlines(), delimiter="\t"))
        require(all(r["TF_Species"] == "Oryza_sativa" and r["TF_ID"].endswith("_3.10")
                    for r in rows), "请使用 CIS-BP 3.10 的 Oryza_sativa 物种包。")
        links = [r for r in rows if r["Motif_ID"] != "."]
        motifs = {r["Motif_ID"] for r in links}
        files = {p.stem for p in (folder / "pwms_all_motifs").glob("*.txt")}
        require(files == motifs, "CIS-BP 关系表与 PWM 文件名不一致。")
        empty = 0
        for motif in sorted(motifs):
            name = f"pwms_all_motifs/{motif}.txt"
            data = (folder / name).read_bytes()
            require(data == archive.read(name), f"{name} 与原 ZIP 不一致")
            lines = data.decode().splitlines()
            require(lines and lines[0].split() == ["Pos", "A", "C", "G", "T"], f"{name} 表头异常")
            if len(lines) == 1:
                empty += 1
            for i, line in enumerate(lines[1:], 1):
                fields = line.split()
                require(fields and fields[0] == str(i), f"{name} 位置编号异常")
                # 原包 M02602 的两个值略高于 1，容许 1e-6 偏差，不改写原始数值。
                check_probabilities(fields[1:], name, upper=1.000001)
    print(f"CIS-BP  {len(rows):,} 行，{len(links):,} 行有 motif，{len(files):,} 个 PWM 文件，"
          f"其中 {empty} 个仅有表头，全部保留")
    require((len(rows), len(links), len(files), empty) == (14695, 13945, 1533, 236),
            "请核对 CIS-BP 3.10 的物种和下载选项。")


def check_planttfdb(folder):
    with gzip.open(folder / "Osj_TF_list.txt.gz", "rt") as handle:
        tf = list(csv.DictReader(handle, delimiter="\t"))
    genes = {r["Gene_ID"] for r in tf}
    require(len({r["TF_ID"] for r in tf}) == len(tf), "Osj 的 TF 转录本编号重复。")
    with (folder / "Osj_TF_binding_motifs_information.txt").open() as handle:
        records = list(csv.DictReader(handle, delimiter="\t"))
    require(all(r["Species"] == "Oryza sativa subsp. japonica" and r["Gene_id"] in genes
                for r in records), "PlantTFDB 物种或 TF 编号不匹配。")
    pairs = Counter((r["Gene_id"], r["Matrix_id"]) for r in records)
    found = Counter()
    with gzip.open(folder / "Osj_TF_binding_motifs.meme.gz", "rt") as handle:
        require(handle.readline().startswith("MEME version"), "缺少 MEME 文件头。")
        for line in handle:
            if line.startswith("MOTIF "):
                _, gene, matrix = line.split()
                header = next((s for s in handle if s.strip()), "")
                width = re.search(r"alength=\s*4\s+w=\s*(\d+)", header)
                require(width and int(width[1]) > 0, f"{matrix} 的矩阵宽度异常")
                for _ in range(int(width[1])):
                    check_probabilities(handle.readline().split(), matrix)
                found[gene, matrix] += 1
    require(found == pairs, "MEME 的 TF 和矩阵编号与信息表不一致。")
    matrices = {r["Matrix_id"] for r in records}
    print(f"PlantTFDB  {len(tf):,} 个转录本，{len(genes):,} 个基因，{len(records)} 条关系，"
          f"{len(matrices)} 个不同 Matrix_id")
    require((len(tf), len(genes), len(records), len(matrices)) == (2408, 1862, 269, 259),
            "请核对 PlantTFDB v5 的 Osj 原件。")
    return genes


def jaspar_records():
    # 固定完整版本号，不随官网的 latest 变化。清单随仓库保存在 tables/。
    path = TABLES / "08_jaspar_core.tsv"
    with path.open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    ids = {r["matrix_id"] for r in rows}
    require(len(rows) == len(ids) == 22 and all(re.fullmatch(r"MA\d{4,}\.\d+", i) for i in ids),
            "JASPAR 清单应含 22 个不同的带版本号的矩阵 ID。")
    require(Counter(r["tax_id"] for r in rows) == {"39947": 6, "4530": 16},
            "请核对 JASPAR 清单的物种范围。")
    return rows


def check_jaspar(folder):
    rows = jaspar_records()
    files = {p.name for p in folder.glob("*.json")}
    require(files == {r["matrix_id"] + ".json" for r in rows}, "JASPAR JSON 文件名与清单不一致。")
    for row in rows:
        mid = row["matrix_id"]
        profile = json.loads((folder / f"{mid}.json").read_text(encoding="utf-8"))
        require(isinstance(profile, dict) and profile["matrix_id"] == mid
                and profile["collection"] == "CORE" and profile["tax_group"] == "plants",
                f"{mid} 的版本或集合不符。")
        require([str(s["tax_id"]) for s in profile["species"]] == [row["tax_id"]]
                and profile["name"] == row["tf_name"] and profile["type"] == row["type"]
                and str(profile["source"]) == row["source"] and profile["uniprot_ids"] == [row["uniprot_id"]],
                f"{mid} 的物种、TF 或实验来源与清单不一致。")

        # PFM 保留计数或权重。每个位点应有四个非负数，合计大于零。
        pfm = profile["pfm"]
        width = int(row["width"])
        require(isinstance(pfm, dict) and set(pfm) == set("ACGT") and width > 0
                and all(isinstance(v, list) and len(v) == width for v in pfm.values()),
                f"{mid} 的 PFM 缺少碱基或长度不符。")
        for column in zip(*(pfm[b] for b in "ACGT")):
            require(all(type(x) in (int, float) and math.isfinite(x) and x >= 0 for x in column)
                    and sum(column) > 0, f"{mid} 的 PFM 数值异常。")
    methods = Counter(r["type"] for r in rows)
    print(f"JASPAR 2026 CORE  {len(rows)} 个矩阵，PBM {methods['PBM']} 个，DAP-seq {methods['DAP-seq']} 个")


CHECKS = {
    "msu7": check_msu7,
    "rap_msu": check_rap,
    "cisbp": check_cisbp,
    "planttfdb": check_planttfdb,
    "jaspar": check_jaspar,
}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("group", nargs="?", choices=CHECKS)
    group = parser.parse_args().group
    ids = {}
    for name in ([group] if group else CHECKS):
        try:
            ids[name] = CHECKS[name](RAW / name)
        except ARCHIVE_ERRORS as error:
            raise SystemExit(f"FAIL  {name}  {error}")
        print(f"PASS  {name}")

    # 五组齐全时再核对编号范围。只报差异，不生成 ID 映射或过滤数据。
    if group is None:
        if ids["planttfdb"] - ids["msu7"]:
            raise SystemExit("FAIL  PlantTFDB 的部分基因未在 MSU7 中找到。")
        missing = ids["rap_msu"] - ids["msu7"]
        print(f"PlantTFDB 的 {len(ids['planttfdb']):,} 个基因均见于 MSU7。")
        print(f"注意  RAP 表中 {len(ids['rap_msu']):,} 个不同 MSU 基因里，"
              f"{len(missing):,} 个未见于 GFF3，原表保持不变。")
        print("PASS  五组参考原件验收完成。")
