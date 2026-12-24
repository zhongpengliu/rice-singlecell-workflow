#!/usr/bin/env python3
"""从与 RNA 计数一致的 MSU7 参考生成每个基因 TSS ±3 kb 的 FASTA。"""

import gzip
import re
from pathlib import Path


ROOT = Path("/public/home/liuzhongpeng/rice_singlecell_atlas")
FASTA = ROOT / "reference/MSU7/MSU7/fasta/genome.fa"
GTF = ROOT / "reference/MSU7/MSU7/genes/genes.gtf.gz"
OUTPUT = ROOT / "scenic_reproduce/reference/Rice_gene_tss_updown3k.fasta"
FLANK = 3000


def read_genome(path):
    """将染色体序列读为 {染色体名: DNA 序列}。"""
    genome = {}
    chrom = None
    parts = []
    with path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                if chrom is not None:
                    genome[chrom] = "".join(parts).upper()
                chrom = line[1:].split()[0]
                if chrom in genome:
                    raise ValueError(f"FASTA 染色体名重复：{chrom}")
                parts = []
            else:
                parts.append(line.strip())
    if chrom is not None:
        genome[chrom] = "".join(parts).upper()
    if not genome:
        raise ValueError("基因组 FASTA 为空")
    return genome


def write_gene_regions(genome, gtf, output):
    """GTF 是 1-based 闭区间；Python 切片是 0-based 半开区间。"""
    seen = set()
    n_genes = 0
    with gzip.open(gtf, "rt") as annotation, output.open("w") as fasta_out:
        for line in annotation:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] != "gene":
                continue

            match = re.search(r'gene_id "([^"]+)"', fields[8])
            if match is None:
                raise ValueError("gene 行缺少 gene_id：" + line[:120])
            gene = match.group(1).replace("LOC_Os", "LOC-Os", 1)
            if gene in seen:
                raise ValueError(f"gene_id 重复：{gene}")
            seen.add(gene)

            chrom, _, _, start, end, _, strand, _, _ = fields
            if chrom not in genome:
                raise ValueError(f"GTF 染色体 {chrom} 不在 FASTA 中")
            if strand not in ("+", "-"):
                raise ValueError(f"基因 {gene} 的链方向无效：{strand}")

            # 正链 TSS 为 GTF start，负链 TSS 为 GTF end。
            tss0 = int(start) - 1 if strand == "+" else int(end) - 1
            left = max(0, tss0 - FLANK)
            right = min(len(genome[chrom]), tss0 + FLANK + 1)
            sequence = genome[chrom][left:right]
            if not sequence:
                raise ValueError(f"基因 {gene} 的 TSS 不在染色体范围内")

            # 保留基因组原始方向；motif 扫描程序会搜索两条 DNA 链。
            fasta_out.write(f">{gene}\n")
            for i in range(0, len(sequence), 80):
                fasta_out.write(sequence[i:i + 80] + "\n")
            n_genes += 1

    if n_genes == 0:
        raise ValueError("GTF 中没有 gene 行；请检查输入注释")
    return n_genes


if __name__ == "__main__":
    if not FASTA.is_file() or not GTF.is_file():
        raise FileNotFoundError(f"请核对输入文件：{FASTA} 和 {GTF}")
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    if OUTPUT.exists():
        raise FileExistsError(f"输出已存在，请先检查，避免覆盖：{OUTPUT}")
    genome = read_genome(FASTA)
    temporary_output = OUTPUT.with_suffix(".fasta.tmp")
    if temporary_output.exists():
        raise FileExistsError(f"临时输出已存在，请先检查：{temporary_output}")
    try:
        count = write_gene_regions(genome, GTF, temporary_output)
        temporary_output.replace(OUTPUT)
    except Exception:
        temporary_output.unlink(missing_ok=True)
        raise
    print(f"完成：{count} 个基因，输出 {OUTPUT}")
