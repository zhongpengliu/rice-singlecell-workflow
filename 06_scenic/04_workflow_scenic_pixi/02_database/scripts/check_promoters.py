"""第 18 步只读复检。由原始 mRNA 和官方模型重选 TSS，逐碱基核对启动子、坐标和基因。"""
import argparse
import gzip
from collections import Counter, defaultdict

from Bio.Seq import reverse_complement
from Bio.SeqIO.FastaIO import SimpleFastaParser

from msu7_inputs import DATABASE, ERRORS, RAW, read_inputs, require

OUTPUT = DATABASE / "promoters"
GENOME = RAW / "msu7/osa1_r7.asm.fa.gz"
COLUMNS = ("gene_id chrom start_1based end_1based strand tss_1based tss_id tss_source tss_count "
           "representative_transcript_id tss_transcript_ids tss_te_transcript_count "
           "upstream_bp downstream_bp tss_in_fasta_1based length_bp n_count").split()


def original_sites():
    # 独立读取第 08、11、15 步原件。这里不使用处理脚本选择的起点。
    lengths, genes, models, _, reps, te = read_inputs()
    positions = defaultdict(lambda: defaultdict(list))
    for tid, tr in models.items():
        pos = tr.end if tr.strand == "-" else tr.start
        positions[tr.gene_id][pos].append(tid)
    official = {models[tid].gene_id: tid for tid in reps}
    expected = defaultdict(dict)
    for gid, gene in genes.items():
        starts = positions[gid]
        rep = official.get(gid, ".")
        if rep != ".":
            pos = next(p for p, ids in starts.items() if rep in ids)
            rule = "representative"
        else:
            pos = sorted(starts, reverse=(gene.strand == "-"))[0]
            rule = "single_tss" if len(starts) == 1 else "five_prime"
        ids = sorted(starts[pos])
        expected[gene.chrom][gid] = (gene.strand, pos, rule, len(starts), rep, ",".join(ids),
                                     len(te.intersection(ids)))
    return lengths, expected


def check_record(chrom, reference, reverse, sites, row, bed, fasta):
    gid = row[0]
    require(gid in sites, f"未知、跨染色体或重复基因 {gid}")
    strand, pos, rule, nsites, rep, ids, nte = sites.pop(gid)

    # 复检先把整条染色体转到转录方向，再以 TSS 为中心量取两侧长度。
    forward = strand == "+"
    dna = reference if forward else reverse
    p = pos - 1 if forward else len(dna) - pos
    up = min(2000, p)
    down = min(500, len(dna) - 1 - p)
    sequence = dna[p - up:p + down + 1]
    left = pos - (up if forward else down)
    right = pos + (down if forward else up)

    require(row[1:6] == [chrom, str(left), str(right), strand, str(pos)], f"{gid} 的坐标、方向或起点不符。")
    require(row[6:12] == [f"{gid}__TSS_{pos}", rule, str(nsites), rep, ids, str(nte)],
            f"{gid} 的起点依据、代表转录本或 TE 计数不符。")
    ns = sequence.count("N")
    require(row[12:] == list(map(str, (up, down, up + 1, len(sequence), ns))), f"{gid} 的长度、TSS 位置或 N 计数不符。")
    require(bed == f"{chrom}\t{left - 1}\t{right}\t{gid}\t0\t{strand}\n", f"{gid} 的 BED6 不符。")
    require(fasta.readline() == f">{gid}\n", f"{gid} 的 FASTA 标题或顺序不符。")
    for i in range(0, len(sequence), 80):
        require(fasta.readline() == sequence[i:i + 80] + "\n", f"{gid} 的序列或行宽不符，检查第 {i + 1} bp 起的行。")
    return (left, right, gid), rule, len(sequence), ns


def check():
    files = {"promoters.fa", "promoters.bed", "promoters.tsv"}
    require(OUTPUT.is_dir() and not OUTPUT.is_symlink(), f"请先检查结果目录 {OUTPUT}")
    require({p.name for p in OUTPUT.iterdir()} == files, "结果文件缺失或有多余文件。")
    require(all(p.is_file() and not p.is_symlink() for p in OUTPUT.iterdir()), "结果须为普通文件。")
    lengths, expected = original_sites()
    rules = Counter()
    total = short = with_n = n_bases = 0
    with gzip.open(GENOME, "rt") as assembly, (OUTPUT / "promoters.fa").open() as fasta, \
            (OUTPUT / "promoters.bed").open() as bed, (OUTPUT / "promoters.tsv").open() as table:
        require(table.readline().rstrip("\n").split("\t") == COLUMNS, "promoters.tsv 表头不符。")
        for name, (title, seq) in zip(lengths, SimpleFastaParser(assembly), strict=True):
            require(title.split()[0] == name and len(seq) == lengths[name], f"参考序列不符 {name}")
            dna = seq.upper()
            reverse = reverse_complement(dna)
            previous = ()
            sites = expected[name]
            for _ in range(len(sites)):
                row = table.readline().rstrip("\n").split("\t")
                require(len(row) == len(COLUMNS), f"{name} 的结果表缺行或列数不符。")
                key, rule, size, ns = check_record(name, dna, reverse, sites, row, bed.readline(), fasta)
                require(key > previous, f"区间排序异常 {row[0]}")
                previous = key
                rules[rule] += 1
                total += size
                short += size < 2501
                with_n += ns > 0
                n_bases += ns
        require(not (table.read(1) or bed.read(1) or fasta.read(1)), "结果有多余记录。")

    require(rules == {"representative": 39049, "single_tss": 16846, "five_prime": 91},
            f"本批起点选择数量不符 {rules}")
    require((total, short, with_n, n_bases) == (140018607, 3, 163, 51954), "请核对 MSU7 组装、窗口和 N 计数。")
    print(f"官方代表 {rules['representative']:,}，无代表且单一起点 {rules['single_tss']:,}，"
          f"无代表且多起点 {rules['five_prime']}。")
    print(f"PASS  18  {sum(rules.values()):,} 条序列，{total:,} bp，边界截短 {short} 条，含 N 的序列 {with_n} 条。")


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    try:
        check()
    except ERRORS as error:
        raise SystemExit(f"FAIL  18  {error}")
