"""第 16 步只读复检。用原始外显子核对起点，逐行检查五份结果，不调用处理脚本。"""
import argparse
import gzip
from collections import defaultdict
from itertools import zip_longest

from msu7_inputs import (ERRORS, GENE_COLUMNS, GFF, OUTPUT, TRANSCRIPT_COLUMNS,
                         TSS_COLUMNS, read_inputs, require)


def exon_starts(transcripts):
    # 独立读取 exon，按 Parent 取最外侧两端。这里不用 gene 的边界推算 TSS。
    spans = {}
    count = 0
    with gzip.open(GFF, "rt") as handle:
        for line in handle:
            if "\texon\t" not in line:
                continue
            chrom, _, kind, left, right, _, strand, _, tags = line.rstrip().split("\t")
            if kind != "exon":
                continue
            tid = dict(s.split("=", 1) for s in tags.split(";") if "=" in s)["Parent"]
            tr = transcripts[tid]
            a, b = int(left), int(right)
            require((chrom, strand) == (tr.chrom, tr.strand) and tr.start <= a <= b <= tr.end,
                    f"{tid} 的外显子越界或方向不符。")
            lo, hi = spans.get(tid, (a, b))
            spans[tid] = min(lo, a), max(hi, b)
            count += 1
    require(count == 312495 and spans.keys() == transcripts.keys(), "请核对外显子数量和 Parent。")
    starts = {}
    for tid, (lo, hi) in spans.items():
        tr = transcripts[tid]
        require((lo, hi) == (tr.start, tr.end), f"{tid} 的外显子边界与 mRNA 不符。")
        starts[tid] = hi if tr.strand == "-" else lo
    return starts


def rows(name, header=None):
    with (OUTPUT / name).open() as handle:
        if header:
            require(handle.readline().rstrip("\n").split("\t") == header, f"{name} 表头不符。")
        for line in handle:
            yield line.rstrip("\n").split("\t")


def check():
    files = {"chrom.sizes", "genes.tsv", "transcripts.tsv", "tss.tsv", "tss.bed"}
    require(OUTPUT.is_dir() and not OUTPUT.is_symlink(), f"请检查结果目录 {OUTPUT}")
    require({p.name for p in OUTPUT.iterdir()} == files, "结果文件缺失或有多余文件。")
    require(all(p.is_file() and not p.is_symlink() for p in OUTPUT.iterdir()), "结果须为普通文件。")
    lengths, genes, transcripts, functions, reps, te = read_inputs()
    require(list(rows("chrom.sizes")) == [[c, str(n)] for c, n in lengths.items()], "chrom.sizes 与组装不符。")
    starts = exon_starts(transcripts)
    order = {chrom: i for i, chrom in enumerate(lengths)}

    # 先核对每个转录本与原件，再从这些已核对的记录汇总基因和位点。
    members = defaultdict(list)
    sites = defaultdict(list)
    seen = set()
    previous = ()
    for fields in rows("transcripts.tsv", TRANSCRIPT_COLUMNS):
        tid = fields[0]
        require(tid in transcripts and tid not in seen, f"转录本未知或重复 {tid}")
        tr = transcripts[tid]
        gid, pos = tr.gene_id, starts[tid]
        gene = genes[gid]
        key = (order[gene.chrom], gene.start, gene.end, gid, tid)
        require(key > previous, f"transcripts.tsv 排序异常 {tid}")
        previous = key
        require(fields[1:6] == [gid, tr.chrom, str(tr.start), str(tr.end), tr.strand],
                f"{tid} 的基因、区间或方向不符。")
        require(fields[6:] == [str(pos), f"{gid}__TSS_{pos}", str(int(tid in reps)),
                               str(int(tid in te)), functions[tid]], f"{tid} 的起点、模型标记或功能不符。")
        members[gid].append(tid)
        sites[gid, pos].append(tid)
        seen.add(tid)
    require(seen == transcripts.keys(), "transcripts.tsv 缺少转录本。")

    rep_by_gene = {transcripts[t].gene_id: t for t in reps}
    seen = set()
    previous = ()
    for fields in rows("genes.tsv", GENE_COLUMNS):
        gid = fields[0]
        require(gid in genes and gid not in seen, f"基因未知或重复 {gid}")
        gene = genes[gid]
        key = (order[gene.chrom], gene.start, gene.end, gid)
        require(key > previous, f"genes.tsv 排序异常 {gid}")
        previous = key
        ids = members[gid]
        rep = rep_by_gene.get(gid, ".")
        require(fields[1:5] == [gene.chrom, str(gene.start), str(gene.end), gene.strand],
                f"{gid} 与原始 gene 边界或方向不符。")
        counts = [len(ids), len({starts[t] for t in ids}), len(te.intersection(ids))]
        require(fields[5:] == [*map(str, counts), rep, str(starts.get(rep, ".")), gene.annotation],
                f"{gid} 的模型统计、代表起点或功能不符。")
        seen.add(gid)
    require(seen == genes.keys(), "genes.tsv 缺少基因。")

    # TSV 和 BED 必须逐行对应。相同染色体位置可以属于不同基因。
    checked = set()
    previous = ()
    for tab, bed in zip_longest(rows("tss.tsv", TSS_COLUMNS), rows("tss.bed")):
        require(tab and bed and len(tab) == 9 and len(bed) == 6, "TSS 表与 BED 行数或列数不符。")
        name, gid, chrom, coord, strand = tab[:5]
        pos = int(coord)
        require((gid, pos) in sites and (gid, pos) not in checked, f"未知或重复起点 {name}")
        gene = genes[gid]
        require((chrom, strand, name) == (gene.chrom, gene.strand, f"{gid}__TSS_{pos}"),
                f"{name} 的染色体、方向或编号不符。")
        key = (order[chrom], pos, gid)
        require(key > previous, f"起点排序异常 {name}")
        previous = key
        ids = sites[gid, pos]
        require(tab[5:] == [str(len(ids)), str(len(te.intersection(ids))),
                            str(int(rep_by_gene.get(gid) in ids)), ",".join(ids)], f"{name} 的转录本归属不符。")
        require(bed == [chrom, str(pos - 1), str(pos), name, "0", strand], f"BED 坐标或字段不符 {name}")
        checked.add((gid, pos))
    require(checked == sites.keys() and len(checked) == 59772, "TSS 表与 BED 缺少基因起点。")
    print(f"基因 {len(genes):,}，转录本 {len(transcripts):,}，代表模型 {len(reps):,}，TE 模型 {len(te):,}。")
    print(f"PASS  16  {len(checked):,} 个基因与起点组合已按外显子复核，五份结果一致。")


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    try:
        check()
    except ERRORS as error:
        raise SystemExit(f"FAIL  16  {error}")
