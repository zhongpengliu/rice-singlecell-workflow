"""第 15 步只读复检。指定组名检查该组，省略组名检查两组。"""
import argparse
import gzip
from collections import Counter, defaultdict

from reference_common import ARCHIVE_ERRORS, GENOME, RAW, require

# UGA Release 7 原件名及压缩字节数。与 15_download.py 共用。
FILES = {
    "msu7_models": {
        "osa1_r7.gene_models.repr.cdna.fa.gz": 17_915_885,
        "osa1_r7.gene_models.repr.pep.fa.gz": 8_669_209,
        "osa1_r7.te_related_models.pep.fa.gz": 5_973_734,
    },
    "msu7_repeats": {
        "osa1_r7.asm.repeat_masked.gff3.gz": 7_843_409,
        "osa1_r7.asm.repeat_masked.fa.gz": 81_748_590,
    },
}
DNA = b"ACGTN"
PROTEIN = b"ACDEFGHIKLMNPQRSTVWXY*"


def fasta(path, alphabet):
    """一次读取一条序列，保留完整模型编号，含 ChrUn、ChrSy 的多个点。"""
    seen = set()
    name = None
    seq = bytearray()
    with gzip.open(path, "rb") as handle:
        for line in handle:
            if line.startswith(b">"):
                if name is not None:
                    require(seq and not seq.translate(None, alphabet), f"{path.name} 序列异常 {name}")
                    yield name, seq
                name = line[1:].split()[0].decode()
                require(name not in seen, f"{path.name} 编号重复 {name}")
                seen.add(name)
                seq = bytearray()
            else:
                if name is None:
                    raise ValueError(f"{path.name} 缺少 FASTA 标题。")
                seq.extend(line.rstrip())
    require(name and seq and not seq.translate(None, alphabet), f"{path.name} 缺少序列或末条异常。")
    yield name, seq


def check_annotation(gff, lengths, te):
    # 用 mRNA 的 Parent 识别基因。代表模型和 TE 模型可属于同一个基因座。
    parent = {}
    exon = Counter()
    with gzip.open(gff, "rt") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip().split("\t")
            kind = fields[2]
            if kind not in ("mRNA", "exon"):
                continue
            tags = dict(s.split("=", 1) for s in fields[8].split(";") if "=" in s)
            if kind == "mRNA":
                parent[tags["ID"]] = tags["Parent"]
            else:
                exon[tags["Parent"]] += int(fields[4]) - int(fields[3]) + 1
    require(len(parent) == 66338 and (lengths.keys() | te.keys()) <= parent.keys(),
            "第 08 步 GFF3 缺少对应模型或版本不符。")
    require(all(exon[t] == n for t, n in lengths.items()), "代表 cDNA 长度与 GFF3 外显子总长不符。")
    reps = {parent[t] for t in lengths}
    related = {parent[t] for t in te}
    require(len(reps) == 39049 and len(related) == 16941 and len(reps & related) == 4
            and (reps | related) == set(parent.values()), "代表和 TE 模型的基因座对应异常。")
    print("08  代表 cDNA 长度与外显子一致。两组共涉及 55,986 个基因座，其中 4 个两组均有。")


def check_models(cdna, pep, te_pep):
    lengths = {name: len(seq) for name, seq in fasta(cdna, DNA)}
    reps = dict(fasta(pep, PROTEIN))
    te = dict(fasta(te_pep, PROTEIN))
    require(len(lengths) == 39049 and lengths.keys() == reps.keys(), "代表 cDNA 与蛋白的编号或数量不符。")
    require(len(te) == 17272 and te.keys().isdisjoint(reps), "TE 模型数量异常或与代表模型编号重复。")
    print("代表 cDNA 和蛋白各 39,049 条，TE 相关模型蛋白 17,272 条。")

    gff = RAW / "msu7/osa1_r7.all_models.gff3.gz"
    if gff.is_file():
        check_annotation(gff, lengths, te)
    else:
        print("未找到第 08 步 GFF3，跳过基因座和外显子比对。")
    full = RAW / "msu7_proteins/osa1_r7.all_models.pep.fa.gz"
    if full.is_file():
        expected = {**reps, **te}
        for name, seq in fasta(full, PROTEIN):
            if name in expected:
                require(seq == expected.pop(name), f"{name} 与第 11 步蛋白序列不一致。")
        require(not expected, "第 11 步全部蛋白中缺少第 15 步模型。")
        print("11  全部 56,321 条所选蛋白与原序列一致。")
    else:
        print("未找到第 11 步全部蛋白，跳过蛋白序列比对。")


def check_repeats(gff, masked):
    # GFF3 起止均从 1 计且包含两端。只在内存中转换为 Python 的切片。
    intervals = defaultdict(list)
    with gzip.open(gff, "rt") as handle:
        require(handle.readline().strip() == "##gff-version 3", "缺少 GFF3 文件头。")
        count = 0
        for count, line in enumerate(handle, 1):
            chrom, source, kind, left, right, _, _, _, tag = line.rstrip().split("\t")
            start, end = int(left) - 1, int(right)
            require(source == "RM" and kind == "repeat_region" and tag.startswith(f"ID=rm_{count};Name=")
                    and 0 <= start < end <= GENOME.get(chrom, 0), f"第 {count} 条重复区间异常。")
            intervals[chrom].append((start, end))
    require(count == 490856 and intervals.keys() == GENOME.keys(), "重复区间数量或染色体集合不符。")

    # 有第 08 步原件时，在其副本上用 N 覆盖各区间，再与官方掩蔽序列逐条比较。
    genome = RAW / "msu7/osa1_r7.asm.fa.gz"
    original = fasta(genome, DNA) if genome.is_file() else None
    lengths = {}
    n_bases = 0
    for chrom, seq in fasta(masked, DNA):
        require(len(seq) == GENOME.get(chrom), f"掩蔽组装序列名或长度异常 {chrom}")
        lengths[chrom] = len(seq)
        n_bases += seq.count(b"N")
        if original is not None:
            name, expected = next(original, ("", b""))
            require(name == chrom and len(expected) == len(seq), f"请核对第 08 步序列顺序和长度 {chrom}")
            for start, end in intervals[chrom]:
                expected[start:end] = b"N" * (end - start)
            require(seq == expected, f"{chrom} 与第 08 步基因组按重复区间掩蔽后的序列不同。")
        else:
            for start, end in intervals[chrom]:
                require(seq.count(b"N", start, end) == end - start, f"{chrom} 重复区间未被完全掩蔽。")
    require(lengths == GENOME and n_bases == 128435553, "掩蔽组装不完整或 N 数量不符。")
    print("重复区间 490,856 条，掩蔽组装 14 条序列，共 374,471,240 bp。")
    if original is not None:
        require(next(original, None) is None, "第 08 步组装存在多余序列。")
        print("08  按重复区间掩蔽后与官方组装逐碱基一致。")
    else:
        print("未找到第 08 步 FASTA，已检查区间内的 N，跳过全序列比对。")


def check(group, folder):
    require(folder.is_dir() and not folder.is_symlink(), f"请检查目录 {folder}")
    files = FILES[group]
    require({p.name for p in folder.iterdir()} == files.keys(), f"{group} 的原件缺失或有多余文件。")
    for name, size in files.items():
        path = folder / name
        require(path.is_file() and not path.is_symlink() and path.stat().st_size == size,
                f"请检查 {name}，本版原件应为 {size:,} 字节。")
    paths = [folder / name for name in files]
    if group == "msu7_models":
        check_models(*paths)
    else:
        check_repeats(*paths)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("group", nargs="?", choices=FILES)
    args = parser.parse_args()
    try:
        for group in [args.group] if args.group else FILES:
            check(group, RAW / group)
            print(f"PASS  {group}  复检通过。")
    except ARCHIVE_ERRORS as error:
        raise SystemExit(f"FAIL  {group}  {error}")
