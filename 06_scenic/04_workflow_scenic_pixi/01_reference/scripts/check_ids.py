"""第 11 步只读复检。给一组名称只检查该组，不给参数则检查全部五组。"""
import argparse
import csv
import gzip
import json
import re
from collections import Counter
from io import TextIOWrapper
from zipfile import ZipFile

from reference_common import ARCHIVE_ERRORS, RAW, TABLES, require


def originals(folder, *names):
    require(folder.is_dir() and not folder.is_symlink(), f"请检查目录 {folder}")
    require({p.name for p in folder.iterdir()} == set(names), f"{folder} 中的文件与清单不符。")
    for name in names:
        p = folder / name
        require(p.is_file() and not p.is_symlink() and p.stat().st_size > 0, f"请检查原件 {p}")


def check_rap(folder):
    gff = "Oryza_sativa.IRGSP-1.0.63.gff3.gz"
    links = "Oryza_sativa.IRGSP-1.0.63.uniprot.tsv.gz"
    originals(folder, gff, links)
    genes = set()
    rap = 0
    with gzip.open(folder / gff, "rt") as handle:
        require(handle.readline().strip() == "##gff-version 3", "缺少 GFF3 文件头。")
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if fields[2] != "gene":
                continue
            attrs = dict(s.split("=", 1) for s in fields[8].split(";") if "=" in s)
            genes.add(attrs["gene_id"])
            if fields[1] == "RAP2022-09-01":
                rap += 1
    require(rap == 35695 and len(genes) == 35806, "请核对 Ensembl Plants 63 的 RAP 版本与基因数。")
    n = 0
    with gzip.open(folder / links, "rt") as handle:
        for n, row in enumerate(csv.DictReader(handle, delimiter="\t"), 1):
            require(row["gene_stable_id"] in genes and row["protein_stable_id"] and row["xref"]
                    and row["db_name"], f"第 {n} 条交叉引用的基因编号或字段异常。")
    require(n == 126230, "Ensembl 交叉引用条数不符。")
    print(f"RAP 来源 gene 记录 {rap:,} 条，Ensembl 对照表 {n:,} 行。")


def check_msu(folder):
    pep = "osa1_r7.all_models.pep.fa.gz"
    info = "osa1_r7.all_models.functional_annotation.txt.gz"
    originals(folder, pep, info)
    proteins = set()
    length = 0
    with gzip.open(folder / pep, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                model = line[1:].split()[0]
                require((not proteins or length > 0) and model not in proteins, f"{model} 重复或前一条为空。")
                proteins.add(model)
                length = 0
            else:
                require(proteins and re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWXY*]+", line.strip()), "蛋白序列异常。")
                length += len(line.strip())
    require(len(proteins) == 66338 and length > 0, "MSU7 蛋白模型数量或末条序列异常。")
    with gzip.open(folder / info, "rt") as handle:
        require(handle.readline().strip() == "model\tannotation", "MSU7 功能表头不符。")
        models = [name for name, note in csv.reader(handle, delimiter="\t")]
    require(len(models) == len(proteins) and set(models) == proteins, "蛋白与功能注释编号不一致。")
    # 已有第 08 步 GFF3 时再比对原始转录本 ID，保留 .1、.2 等后缀。
    gff = RAW / "msu7/osa1_r7.all_models.gff3.gz"
    if gff.is_file():
        with gzip.open(gff, "rt") as handle:
            ids = {line.split("\t")[8].split(";")[0].removeprefix("ID=")
                   for line in handle if "\tmRNA\t" in line}
        require(ids == proteins, "蛋白编号与第 08 步 MSU7 转录本不一致。")
        print("与第 08 步 MSU7 的 mRNA 编号完全一致。")
    else:
        print("未找到第 08 步 MSU7 GFF3，跳过跨文件比对。")
    print(f"MSU7 蛋白及功能注释各 {len(proteins):,} 条。")


def check_oryzabase(folder):
    aliases = "OryzabaseGeneListAll.tsv"
    links = "RiceID_IRGSP1.0.zip"
    originals(folder, aliases, links)
    # 原表有同名列和带引号的换行。按列号读取，不能直接按文本行计数。
    with (folder / aliases).open(encoding="utf-8-sig", newline="") as handle:
        rows = csv.reader(handle, delimiter="\t")
        header = next(rows, [])
        require(header[:3] == ["Trait Gene Id", "CGSNL Gene Symbol", "Gene symbol synonym(s)"]
                and header[12:14] == ["RAP ID", "MSU ID"], "Oryzabase 基因表头不符。")
        ids = set()
        for row in rows:
            require(len(row) == 20 and row[0].isdigit() and row[0] not in ids, "性状基因 ID 或列数异常。")
            ids.add(row[0])
    require(len(ids) == 22360, "Oryzabase 原表条数已变动或下载不完整，请核实版本。")
    with ZipFile(folder / links) as archive:
        require(archive.namelist() == ["rice_id_20140620174522.txt"], "请核对 Rice ID IRGSP 1.0 版本。")
        with TextIOWrapper(archive.open(archive.namelist()[0]), encoding="utf-8", newline="") as handle:
            rows = csv.reader(handle, delimiter="\t")
            head = next(rows, [])
            require(head[:2] == ["rapLocus", "rapId"] and head[6] == "tigrId"
                    and head[-2] == "uniprotAccessionNo", "Rice ID 表头不符。")
            n = 0
            for n, row in enumerate(rows, 1):
                require(len(row) == 23, f"Rice ID 第 {n} 条记录列数异常。")
    require(n == 138933, "Rice ID 历史表条数不符。")
    print(f"Oryzabase 性状基因 {len(ids):,} 条，Rice ID 历史表 {n:,} 条。")


def check_uniprot(folder):
    originals(folder, "UP000059680.json", "UP000059680.tsv.gz")
    meta = json.loads((folder / "UP000059680.json").read_text())
    require(meta["id"] == "UP000059680" and meta["taxonomy"]["taxonId"] == 39947
            and meta["strain"] == "cv. Nipponbare" and meta["proteomeType"] == "Reference proteome",
            "UniProt 元数据不是指定的日本晴参考蛋白组。")
    entries = set()
    with gzip.open(folder / "UP000059680.tsv.gz", "rt") as handle:
        rows = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        require({"Gene Names", "Gene Names (ordered locus)", "GeneID", "EnsemblPlants", "RefSeq"}
                <= set(rows.fieldnames or []), "UniProt 表缺少编号列。")
        for row in rows:
            uid = row["Entry"]
            require(uid and uid not in entries and row["Organism (ID)"] == "39947"
                    and "UP000059680:" in row["Proteomes"] and row["RefSeq"] is not None,
                    f"UniProt {uid} 重复、品种归属不符或列数异常。")
            entries.add(uid)
    require(len(entries) == meta["proteinCount"] == 48896, "请核对 UniProt 版本和蛋白条目总数。")
    print(f"UP000059680 日本晴参考蛋白组 {len(entries):,} 个不同的 UniProt 编号。")
    return entries


def jaspar_index():
    # 一个 UniProt 编号可以被多个 JASPAR 矩阵引用。核对第 08 步的全部原始引用。
    with (TABLES / "08_jaspar_core.tsv").open() as handle:
        source = list(csv.DictReader(handle, delimiter="\t"))
    with (TABLES / "11_jaspar_ids.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    require(len(rows) == len({r["uniprot_id"] for r in rows}) == 21 and len(source) == 22,
            "JASPAR 的矩阵数或不同蛋白编号数不符。")
    for row in rows:
        uid = row["uniprot_id"]
        refs = [r for r in source if r["uniprot_id"] == uid]
        require(refs and row["matrix_ids"].split(",") == [r["matrix_id"] for r in refs]
                and row["jaspar_tf_names"].split(",") == [r["tf_name"] for r in refs],
                f"{uid} 与第 08 步 JASPAR 清单不一致。")
        if row["status"] == "deleted":
            require(row["unisave_version"].isdigit() and row["tax_id"] == "39947",
                    f"{uid} 的 UniSave 版本或历史物种异常。")
        else:
            require(row["unisave_version"] == ".", f"{uid} 不应指定 UniSave 版本。")
    require(Counter(r["status"] for r in rows) == {"reference": 13, "deleted": 6, "outside": 2},
            "请核对 JASPAR 蛋白编号分类。")
    return rows


def check_jaspar_ids(folder):
    rows = jaspar_index()
    old = {r["uniprot_id"]: r["unisave_version"] for r in rows if r["status"] == "deleted"}
    history = [f"{uid}.v{version}.txt" for uid, version in old.items()]
    originals(folder, "JASPAR2026_UniProtKB.json", "AP003273.tsv", *history)
    data = json.loads((folder / "JASPAR2026_UniProtKB.json").read_text())["results"]
    by_id = {item["primaryAccession"]: item for item in data}
    require(len(data) == len(by_id) == 21, "UniProt 未完整返回 21 个不同编号。")
    reference = set()
    for row in rows:
        uid = row["uniprot_id"]
        item = by_id[uid]
        if uid in old:
            require(item["inactiveReason"]["inactiveReasonType"] == "DELETED", f"{uid} 状态已变化。")
            record = (folder / f"{uid}.v{old[uid]}.txt").read_text()
            require(f"AC   {uid};" in record and f"entry version {old[uid]}." in record
                    and "NCBI_TaxID=39947" in record and record.rstrip().endswith("//"),
                    f"{uid} 的历史条目、版本或物种异常。")
            if uid == "Q5N9C9":
                require("DR   EMBL; AP003273;" in record, "Q5N9C9 来源序列已变化。")
            else:
                require("STRAIN=cv. Nipponbare" in record, f"{uid} 历史品种标注异常。")
            continue
        require(str(item["organism"]["taxonId"]) == row["tax_id"], f"{uid} 物种信息已变化。")
        proteomes = {x["id"] for x in item["uniProtKBCrossReferences"] if x["database"] == "Proteomes"}
        if "UP000059680" in proteomes:
            reference.add(uid)
    require(reference == {r["uniprot_id"] for r in rows if r["status"] == "reference"},
            "JASPAR 引用的日本晴参考蛋白组成员已变化。")
    with (folder / "AP003273.tsv").open() as handle:
        ena, = csv.DictReader(handle, delimiter="\t")
    require(ena["accession"] == "AP003273" and ena["tax_id"] == "39947" and ena["cultivar"] == "Nipponbare",
            "Q5N9C9 关联的 ENA 品种证据不符。")
    print("JASPAR 引用 21 个编号，13 个属当前日本晴参考组，6 个已删除，2 个属其他分类。")
    return reference


CHECKS = {"rap_ensembl": check_rap, "msu7_proteins": check_msu, "oryzabase": check_oryzabase,
          "uniprot": check_uniprot, "jaspar_ids": check_jaspar_ids}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("group", nargs="?", choices=CHECKS)
    args = parser.parse_args()
    results = {}
    try:
        for group in ([args.group] if args.group else CHECKS):
            results[group] = CHECKS[group](RAW / group)
            print(f"PASS  {group}")
        if args.group is None:
            for row in jaspar_index():
                uid = row["uniprot_id"]
                require((uid in results["uniprot"]) == (uid in results["jaspar_ids"]),
                        f"{uid} 在两份 UniProt 原件中的归属不一致。")
            print("PASS  第 11 步五组编号原件复检完成。")
    except ARCHIVE_ERRORS as error:
        raise SystemExit(f"FAIL  {group}  {error}")
