"""第 18 步。日本晴 MSU7 每个基因取一个启动子窗口，输出到 02_database/promoters/。"""
import argparse
import csv
import gzip
import subprocess
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from msu7_inputs import (DATABASE, ERRORS, GENE_COLUMNS, OUTPUT as ANNOTATION,
                         RAW, TSS_COLUMNS, require)

GENOME = RAW / "msu7/osa1_r7.asm.fa.gz"  # 第 08 步未掩蔽基因组
OUTPUT = DATABASE / "promoters"
UPSTREAM = 2000
DOWNSTREAM = 500
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def rows(name, columns):
    with (ANNOTATION / name).open() as f:
        reader = csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        require(reader.fieldnames == columns, f"第 16 步 {name} 表头不符。")
        for row in reader:
            require(None not in row and None not in row.values(), f"{name} 第 {reader.line_num} 行列数不符。")
            yield row


def choose_site(gene, sites):
    # 优先官方代表转录本。缺失时取唯一 TSS 或转录方向最靠 5′ 的注释 TSS。
    gid = gene["gene_id"]
    rep = gene["representative_transcript_id"]
    if rep != ".":
        pos = int(gene["representative_tss_1based"])
        require(pos in sites and rep in sites[pos]["transcript_ids"].split(","), f"{gid} 的代表起点不符。")
        return pos, "representative"
    require(gene["representative_tss_1based"] == ".", f"{gid} 无代表模型却有代表起点。")
    if len(sites) == 1:
        return next(iter(sites)), "single_tss"
    return (min(sites) if gene["strand"] == "+" else max(sites)), "five_prime"


def window(pos, strand, length):
    # pos 从 1 开始。返回 BED 和 Python 切片共用的左闭右开坐标。
    left, right = (UPSTREAM, DOWNSTREAM) if strand == "+" else (DOWNSTREAM, UPSTREAM)
    return max(0, pos - 1 - left), min(length, pos + right)


def intervals(sizes):
    by_gene = defaultdict(dict)
    for site in rows("tss.tsv", TSS_COLUMNS):
        gid, pos = site["gene_id"], int(site["tss_1based"])
        require(site["tss_id"] == f"{gid}__TSS_{pos}" and pos not in by_gene[gid], f"起点编号错误或重复 {gid}")
        by_gene[gid][pos] = site

    regions = defaultdict(list)
    for gene in rows("genes.tsv", GENE_COLUMNS):
        gid, chrom, strand = gene["gene_id"], gene["chrom"], gene["strand"]
        sites = by_gene.pop(gid, {})
        rep = gene["representative_transcript_id"]
        require(sites and len(sites) == int(gene["tss_count"]) and strand in {"+", "-"},
                f"{gid} 的基因、方向或起点数不符。")
        for pos, site in sites.items():
            require((site["chrom"], site["strand"]) == (chrom, strand)
                    and 1 <= int(gene["start_1based"]) <= pos <= int(gene["end_1based"]) <= sizes[chrom],
                    f"{gid} 起点越界或方向错误。")
            require(site["has_representative"] == str(int(rep in site["transcript_ids"].split(","))),
                    f"{gid} 代表模型标记不符。")
        pos, rule = choose_site(gene, sites)
        start, end = window(pos, strand, sizes[chrom])
        regions[chrom].append((start, end, gid, sites[pos], rule, len(sites), rep))
    require(not by_gene and sum(map(len, regions.values())) == 55986, "请检查第 16 步基因与起点是否齐全。")
    return regions


def chromosomes():
    # 每次只处理一条染色体，不解压到原件目录，不生成索引。
    name = None
    dna = bytearray()
    with gzip.open(GENOME, "rb") as f:
        for line in f:
            if line.startswith(b">"):
                if name is not None:
                    yield name, dna.upper()
                name = line[1:].split()[0].decode()
                dna = bytearray()
            else:
                require(name is not None, "基因组 FASTA 缺少标题。")
                dna.extend(line.strip())
    if name is not None:
        yield name, dna.upper()


def extract(folder):
    with (ANNOTATION / "chrom.sizes").open() as f:
        sizes = {name: int(n) for name, n in csv.reader(f, delimiter="\t")}
    require(len(sizes) == 14 and sum(sizes.values()) == 374471240, "请核对第 16 步 chrom.sizes。")
    regions = intervals(sizes)
    seen = []
    count = short = with_n = 0
    with (folder / "promoters.fa").open("x") as fasta, (folder / "promoters.bed").open("x") as bed, \
            (folder / "promoters.tsv").open("x") as table:
        write = csv.writer(table, delimiter="\t", lineterminator="\n").writerow
        write(("gene_id chrom start_1based end_1based strand tss_1based tss_id tss_source tss_count "
               "representative_transcript_id tss_transcript_ids tss_te_transcript_count "
               "upstream_bp downstream_bp tss_in_fasta_1based length_bp n_count").split())
        for chrom, dna in chromosomes():
            require(chrom not in seen and len(dna) == sizes[chrom] and not dna.translate(None, b"ACGTN"),
                    f"{chrom} 重复、长度不符或含未知字符。")
            seen.append(chrom)
            for start, end, gid, site, rule, nsites, rep in sorted(regions[chrom]):
                strand, pos = site["strand"], int(site["tss_1based"])
                seq = dna[start:end].decode()
                up, down = pos - 1 - start, end - pos
                if strand == "-":
                    seq = seq.translate(COMPLEMENT)[::-1]
                    up, down = down, up
                # FASTA 只写原始 MSU7 基因号。负链已反向互补，BED 仍为基因组坐标。
                fasta.write(f">{gid}\n")
                for i in range(0, len(seq), 80):
                    fasta.write(seq[i:i + 80] + "\n")
                bed.write(f"{chrom}\t{start}\t{end}\t{gid}\t0\t{strand}\n")
                ns = seq.count("N")
                write([gid, chrom, start + 1, end, strand, pos, site["tss_id"], rule, nsites, rep,
                       site["transcript_ids"], site["te_transcript_count"], up, down, up + 1, len(seq), ns])
                count += 1
                short += len(seq) < UPSTREAM + 1 + DOWNSTREAM
                with_n += ns > 0
    require(seen == list(sizes) and count == 55986, "参考序列顺序或提取的基因数量异常。")
    print(f"共 {count:,} 条，边界截短 {short} 条，含 N 的序列 {with_n} 条。")


def main():
    require(not OUTPUT.exists() and not OUTPUT.is_symlink(), f"{OUTPUT} 已存在，停止。请运行 check_promoters.py。")
    # 三份结果写齐再一起移入目标位置，避免失败或并发时留下残缺结果。
    with TemporaryDirectory(dir=DATABASE, prefix=".promoters-") as tmp:
        folder = Path(tmp) / "promoters"
        folder.mkdir()
        extract(folder)
        subprocess.run(["mv", "-nT", folder, OUTPUT], check=True)
        require(not folder.exists(), f"{OUTPUT} 已存在，未覆盖。")
    print(f"PASS  18  已写入 {OUTPUT}，请单独运行 check_promoters.py。")


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    try:
        main()
    except ERRORS + (csv.Error, subprocess.CalledProcessError) as error:
        raise SystemExit(f"FAIL  18  {error}")
