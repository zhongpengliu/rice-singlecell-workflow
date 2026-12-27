"""第 17 步。将 TF 来源记录统一到日本晴 MSU7 基因。完成后查看 02_database/tf_mapping/。"""
import argparse
import csv
import subprocess
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from tf_inputs import (DATABASE, GENE_HEADER, INPUT_ERRORS, MAP_HEADER, OUTPUT, RAP_HEADER,
                       annotation, joined, rap_evidence, require, source_records)


def rap_result(candidates, genes, span):
    # 保留所有历史候选。即使只剩一个当前基因或只有一个区间重叠，也不自动拆解一对多。
    if not candidates:
        return "no_link", "."
    if len(candidates) > 1:
        return "multiple_msu", "."
    gid = next(iter(candidates))
    if gid not in genes:
        return "missing_msu7", "."
    if span[0] == ".":
        return "missing_rap63", "."
    return "mapped", gid


def map_rap(folder, records, genes, parents, traits, up):
    results = {}
    with (folder / "rap_evidence.tsv").open("x") as f:
        write = csv.writer(f, delimiter="\t", lineterminator="\n").writerow
        write(RAP_HEADER)
        for key, state, old, rice, trait, protein, span in rap_evidence(records, traits, up):
            # 现有模型取第 16 步的 Parent。旧模型缺失时，仅保留经格式检查的历史基因号。
            candidates = trait | protein
            for tid in old | rice:
                candidates.add(parents.get(tid, tid.rsplit(".", 1)[0]))
            chrom, start, end, strand = span
            same = set()
            for gid in candidates & genes.keys():
                g = genes[gid]
                if (g["chrom"], g["strand"]) == (chrom, strand):
                    if int(g["start_1based"]) <= int(end) and int(start) <= int(g["end_1based"]):
                        same.add(gid)
            status, gid = rap_result(candidates, genes, span)
            if status == "mapped" and gid not in same:
                status, gid = "interval_conflict", "."
            write([key, state, joined(old), joined(rice), joined(trait), joined(protein), *span,
                   joined(candidates), joined(same), status, gid])
            results[key] = status, gid, joined(candidates), same
    return results


def resolve(r, genes, parents, rap):
    # 依次返回对应方式、判定、MSU7 基因、候选列表。原始记录始终保留。
    if r.source in {"PlantTFDB", "GSE299004"}:
        gid = parents[r.source_tf_id]
        if r.source == "PlantTFDB":
            require(gid == r.reported_msu_id, f"PlantTFDB 与 MSU7 Parent 冲突 {r.record_id}")
        return "msu_parent", "mapped", gid, gid
    if r.rap_id == ".":
        if r.reported_msu_id != ".":
            require(r.reported_msu_id in genes, f"未知 MSU7 基因 {r.reported_msu_id}")
            return "msu_gene", "mapped", r.reported_msu_id, r.reported_msu_id
        reason = {"outside": "outside_reference", "deleted": "no_locus"}.get(r.protein_status, "unrecognized_id")
        return "none", reason, ".", "."

    status, gid, candidates, same = rap[r.rap_id]
    if r.reported_msu_id != ".":
        # 蛋白条目明列 MSU 时还要求它是唯一同链重叠的候选。RAP 表自身的歧义不消除。
        require(r.protein_status == "reference" and same == {r.reported_msu_id},
                f"参考蛋白与基因座不符 {r.uniprot_id}")
        return "protein_msu", "mapped", r.reported_msu_id, candidates
    if r.source == "GSE266156":
        require(gid == "LOC_Os01g43650" and genes[gid]["annotation"].startswith("WRKY11,"),
                "请复核 OsWRKY11 的多来源注释。")
        method = "symbol_checked"
    elif r.source == "GSE207402":
        method = "jaspar_link"
    elif r.protein_status == "deleted":
        method = "unisave_rap"
    elif r.protein_status == "reference":
        method = "protein_rap"
    else:
        method = "rap"
    return method, status, gid, candidates


def standardize(folder):
    genes, parents = annotation()
    records, traits, up = source_records()
    rap = map_rap(folder, records, genes, parents, traits, up)
    members = defaultdict(list)
    counts = Counter()
    with (folder / "tf_id_map.tsv").open("x") as f:
        write = csv.writer(f, delimiter="\t", lineterminator="\n").writerow
        write(MAP_HEADER)
        for r in records:
            method, status, gid, candidates = resolve(r, genes, parents, rap)
            write([*r, method, status, gid, candidates])
            counts[status] += 1
            if status == "mapped":
                members[gid].append(r)

    # 汇总表保留各来源并集。单列名单只收 PlantTFDB 基因，不按 TE 或 motif 状态筛选。
    with (folder / "tf_genes.tsv").open("x") as f, (folder / "planttfdb_tfs.txt").open("x") as ids:
        write = csv.writer(f, delimiter="\t", lineterminator="\n").writerow
        write(GENE_HEADER)
        for gid in sorted(members):
            g = genes[gid]
            group = members[gid]
            plant = [r for r in group if r.source == "PlantTFDB"]
            if plant:
                print(gid, file=ids)
            write([gid, int(bool(plant)), joined(r.family for r in plant), joined(r.record_id for r in plant),
                   joined(r.record_id for r in group if r.source == "CIS-BP"),
                   joined(r.record_id for r in group if r.source == "JASPAR"),
                   joined(r.source for r in group if r.source.startswith("GSE") or r.source == "Cold"),
                   g["representative_transcript_id"], g["te_transcript_count"], g["transcript_count"]])
    print(f"来源记录 {len(records):,}，已对应 {counts['mapped']:,}，未定 {len(records)-counts['mapped']:,}。")
    print(f"各来源合计 {len(members):,} 个不同 MSU7 基因。")


def main():
    require(not OUTPUT.exists() and not OUTPUT.is_symlink(), f"{OUTPUT} 已存在，停止。请运行 check_tf_ids.py。")
    # 四份结果写齐再一起移入目标目录，避免失败时留下不完整的正式结果。
    with TemporaryDirectory(dir=DATABASE, prefix=".tf-") as tmp:
        folder = Path(tmp) / "tf_mapping"
        folder.mkdir()
        standardize(folder)
        subprocess.run(["mv", "-nT", folder, OUTPUT], check=True)
        require(not folder.exists(), f"{OUTPUT} 已存在，未覆盖。")
    print(f"PASS  17  已写入 {OUTPUT}，请单独运行 check_tf_ids.py。")


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    try:
        main()
    except INPUT_ERRORS + (subprocess.CalledProcessError,) as error:
        raise SystemExit(f"FAIL  17  {error}")
