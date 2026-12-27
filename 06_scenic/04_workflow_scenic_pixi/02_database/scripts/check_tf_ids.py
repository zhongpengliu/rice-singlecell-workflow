"""第 17 步只读复检。核对原始注释、蛋白和候选，逐行检查四份结果，不调用处理脚本。"""
import argparse
import gzip
import json
from collections import Counter, defaultdict
from itertools import zip_longest

from msu7_inputs import GFF
from tf_inputs import (GENE_HEADER, INPUT_ERRORS, MAP_HEADER, OUTPUT, RAP_HEADER, RAW,
                       annotation, joined, rap_evidence, require, rows, source_records)


def check_originals(genes, parents, records):
    # 独立从 MSU7 GFF3 验证区间、链和每个 Parent，避免仅凭后缀核对。
    seen = set()
    with gzip.open(GFF, "rt") as f:
        for line in f:
            if "\tgene\t" not in line and "\tmRNA\t" not in line:
                continue
            chrom, _, kind, left, right, _, strand, _, text = line.rstrip().split("\t")
            fields = dict(s.split("=", 1) for s in text.split(";") if "=" in s)
            key = fields["ID"]
            if kind == "gene":
                g = genes[key]
                require((g["chrom"], g["start_1based"], g["end_1based"], g["strand"]) ==
                        (chrom, left, right, strand), f"第 16 步基因区间不符 {key}")
            else:
                require(parents[key] == fields["Parent"], f"第 16 步 Parent 不符 {key}")
            require(key not in seen, f"MSU7 编号重复 {key}")
            seen.add(key)
    require(seen == genes.keys() | parents.keys(), "第 16 步编号与 GFF3 不一致。")

    # 交叉引用表含基因名称等字段。只比较明确的蛋白记录，不按名称猜编号。
    proteins = {r.uniprot_id: r.rap_id for r in records if r.uniprot_id != "."}
    matched = set()
    for r in rows(RAW / "rap_ensembl/Oryza_sativa.IRGSP-1.0.63.uniprot.tsv.gz"):
        uid = r["xref"]
        if uid in proteins and r["db_name"] in {"Uniprot/SWISSPROT", "Uniprot/SPTREMBL"}:
            require(r["gene_stable_id"] == proteins[uid], f"Ensembl 蛋白交叉引用不符 {uid}")
            matched.add(uid)
    require(len(matched) == 17, "请核对第 11 步的蛋白交叉引用版本。")
    for r in records:
        if r.source == "JASPAR":
            item = json.loads((RAW / f"jaspar/{r.record_id}.json").read_text())
            require((item["matrix_id"], item["name"], item["uniprot_ids"]) == (r.record_id, r.tf_name, [r.uniprot_id]),
                    f"JASPAR 原件不符 {r.record_id}")


def check_rap(records, genes, traits, up):
    verified = {}
    observed = rows(OUTPUT / "rap_evidence.tsv", RAP_HEADER)
    for evidence, line in zip_longest(rap_evidence(records, traits, up), observed):
        require(evidence and line, "RAP 证据行数不符。")
        key, state, old, rice, trait, protein, span = evidence
        # 历史模型格式已限定为 LOC_Os...加数字后缀。这里独立从前缀重建历史候选。
        all_ids = {t.split(".")[0] for t in old | rice} | trait | protein
        actual = set()
        for gid in all_ids & genes.keys():
            g = genes[gid]
            if g["chrom"] == span[0] and g["strand"] == span[3]:
                left = max(int(span[1]), int(g["start_1based"]))
                right = min(int(span[2]), int(g["end_1based"]))
                if left <= right:
                    actual.add(gid)
        if not all_ids:
            status = "no_link"
        elif len(all_ids) > 1:
            status = "multiple_msu"
        elif not all_ids <= genes.keys():
            status = "missing_msu7"
        elif span[0] == ".":
            status = "missing_rap63"
        else:
            status = "mapped" if actual else "interval_conflict"
        gid = joined(actual) if status == "mapped" else "."
        require(list(line.values()) == [key, state, joined(old), joined(rice), joined(trait), joined(protein),
                                        *span, joined(all_ids), joined(actual), status, gid], f"RAP 证据不符 {key}")
        verified[key] = line
    return verified


def check_map(records, genes, parents, rap):
    groups = defaultdict(list)
    counts = Counter()
    observed = rows(OUTPUT / "tf_id_map.tsv", list(MAP_HEADER))
    for r, line in zip_longest(records, observed):
        require(r and line, "来源记录行数不符。")
        require(tuple(line[k] for k in r._fields) == r, f"原编号、标签或排序不符 {r.record_id}")
        if r.rap_id != ".":
            link = rap[r.rap_id]
            candidates = link["candidate_gene_ids"]
            status, gid = link["status"], link["gene_id"]
            if r.reported_msu_id != ".":
                method, status, gid = "protein_msu", "mapped", r.reported_msu_id
                require(gid == link["overlapping_gene_ids"] and gid in link["uniprot_genes"].split("|"),
                        f"蛋白缺乏唯一同链支持 {r.uniprot_id}")
            elif r.source == "GSE266156":
                method = "symbol_checked"
                require(gid == "LOC_Os01g43650" and "WRKY11" in genes[gid]["annotation"], "OsWRKY11 不符。")
            elif r.source == "GSE207402":
                method = "jaspar_link"
            else:
                method = {"reference": "protein_rap", "deleted": "unisave_rap", ".": "rap"}[r.protein_status]
                if method == "rap":
                    require(r.rap_id.upper() == r.source_tf_id, f"RAP 大小写转换不符 {r.record_id}")
        elif r.source in {"PlantTFDB", "GSE299004"}:
            method, status = "msu_parent", "mapped"
            gid = candidates = parents[r.source_tf_id]
            require(r.reported_msu_id == (gid if r.source == "PlantTFDB" else "."), f"转录本归属错误 {r.record_id}")
        elif r.reported_msu_id in genes:
            method, status = "msu_gene", "mapped"
            gid = candidates = r.source_tf_id
        else:
            method, gid, candidates = "none", ".", "."
            status = {"outside": "outside_reference", "deleted": "no_locus", ".": "unrecognized_id"}[r.protein_status]
        require(list(line.values())[-4:] == [method, status, gid, candidates], f"映射结果不符 {r.record_id}")
        counts[status] += 1
        if status == "mapped":
            require(gid in genes, f"基因未收录于 MSU7 {gid}")
            groups[gid].append(r)
    require(counts == {"mapped": 3976, "multiple_msu": 28, "no_link": 27, "missing_msu7": 5, "missing_rap63": 4,
                       "unrecognized_id": 5, "outside_reference": 2, "no_locus": 1}, f"本批映射数量不符 {counts}")
    return groups


def check_genes(groups, genes):
    observed = rows(OUTPUT / "tf_genes.tsv", GENE_HEADER)
    official = []
    for gid, line in zip_longest(sorted(groups), observed):
        require(gid and line, "基因汇总行数不符。")
        ids = defaultdict(set)
        families = set()
        for r in groups[gid]:
            ids[r.source].add(r.record_id)
            if r.source == "PlantTFDB":
                families.add(r.family)
        if families:
            official.append(gid)
        dap = ids.keys() - {"CIS-BP", "JASPAR", "PlantTFDB"}
        gene = genes[gid]
        expected = [gid, str(int(bool(families))), joined(families), joined(ids["PlantTFDB"]),
                    joined(ids["CIS-BP"]), joined(ids["JASPAR"]), joined(dap), gene["representative_transcript_id"],
                    gene["te_transcript_count"], gene["transcript_count"]]
        require(list(line.values()) == expected, f"基因汇总或排序不符 {gid}")
    names = (OUTPUT / "planttfdb_tfs.txt").read_text().splitlines()
    require(names == official and len(names) == 1862 and len(groups) == 2072, "PlantTFDB 名单或并集数量异常。")
    print(f"PlantTFDB 名单 {len(names):,} 个基因，各来源并集 {len(groups):,} 个基因。")


def check():
    files = {"tf_id_map.tsv", "rap_evidence.tsv", "tf_genes.tsv", "planttfdb_tfs.txt"}
    require(OUTPUT.is_dir() and not OUTPUT.is_symlink(), f"请先检查结果目录 {OUTPUT}")
    require({p.name for p in OUTPUT.iterdir()} == files, "结果文件缺失或有多余文件。")
    require(all(p.is_file() and not p.is_symlink() for p in OUTPUT.iterdir()), "结果须为普通文件。")
    genes, parents = annotation()
    records, traits, up = source_records()
    check_originals(genes, parents, records)
    rap = check_rap(records, genes, traits, up)
    require(len(rap) == 1527, "本批 RAP 编号数量不符。")
    groups = check_map(records, genes, parents, rap)
    check_genes(groups, genes)
    mapped = sum(map(len, groups.values()))
    print(f"PASS  17  已复核 {len(rap):,} 个 RAP 编号和 {len(records):,} 条来源记录，"
          f"已对应 {mapped:,}，未定 {len(records)-mapped:,}。")


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    try:
        check()
    except INPUT_ERRORS as error:
        raise SystemExit(f"FAIL  17  {error}")
