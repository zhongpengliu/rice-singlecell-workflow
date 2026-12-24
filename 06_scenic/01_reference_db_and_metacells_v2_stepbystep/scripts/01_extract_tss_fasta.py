#!/usr/bin/env python3
"""scenic_v2 步骤 01：提取 MSU7 每个基因 TSS 上下游 3 kb 的 DNA 序列。

读取：01_inputs/manifest.yaml 里的 genome_fasta、tss_gtf（只读）。
写出：02_cistarget_db/01_tss/ 下的
  - Rice_gene_tss.fasta   每个基因一条，序列 ID 为 LOC-Os...（pySCENIC 用连字符）
  - Rice_gene_tss.bed     每个区间的坐标（0-based 半开，BED 标准）
  - gene_id_map.tsv       原始 LOC_Os 与 LOC-Os 的对应
  - tss_summary.txt       统计：基因数、长度、被染色体末端截短的个数、N 碱基比例
输出已存在时停止，不覆盖。
"""
import gzip
import re
import sys
from collections import Counter
from pathlib import Path

PROJECT = Path("/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_v2_stepbystep")
MANIFEST = PROJECT / "01_inputs" / "manifest.yaml"
OUTDIR = PROJECT / "02_cistarget_db" / "01_tss"
FLANK = 3000


def read_manifest(path):
    """只取 inputs 下的 key: value（不依赖 PyYAML）。"""
    vals = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        m = re.match(r"^\s+(\w+):\s+(/\S+)", line)
        if m:
            vals[m.group(1)] = m.group(2)
    return vals


def read_genome(path):
    genome, chrom, parts = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if chrom is not None:
                    genome[chrom] = "".join(parts).upper()
                chrom = line[1:].split()[0]
                if chrom in genome:
                    sys.exit(f"FASTA 染色体名重复：{chrom}")
                parts = []
            else:
                parts.append(line.strip())
    if chrom is not None:
        genome[chrom] = "".join(parts).upper()
    return genome


def main():
    m = read_manifest(MANIFEST)
    fasta, gtf = Path(m["genome_fasta"]), Path(m["tss_gtf"])
    for p in (fasta, gtf):
        if not p.is_file():
            sys.exit(f"输入不存在：{p}")

    OUTDIR.mkdir(parents=True, exist_ok=True)
    out_fa = OUTDIR / "Rice_gene_tss.fasta"
    if out_fa.exists():
        sys.exit(f"输出已存在，停止以免覆盖：{out_fa}")

    print(f"读取基因组：{fasta}", flush=True)
    genome = read_genome(fasta)
    print(f"  {len(genome)} 条序列", flush=True)

    tmp = out_fa.with_suffix(".fasta.tmp")
    seen = set()
    n = n_trunc = 0
    lengths = Counter()
    chrom_count = Counter()
    strand_count = Counter()
    n_bases = total_bases = 0
    with gzip.open(gtf, "rt") as ann, open(tmp, "w") as fo, \
            open(OUTDIR / "Rice_gene_tss.bed", "w") as bed, \
            open(OUTDIR / "gene_id_map.tsv", "w") as idmap:
        idmap.write("msu_gene_id\tscenic_gene_id\tchrom\ttss_1based\tstrand\n")
        for line in ann:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9 or f[2] != "gene":
                continue
            mm = re.search(r'gene_id "([^"]+)"', f[8])
            if mm is None:
                sys.exit("gene 行缺少 gene_id：" + line[:120])
            raw_id = mm.group(1)
            gene = raw_id.replace("LOC_Os", "LOC-Os", 1)
            if gene in seen:
                sys.exit(f"gene_id 重复：{gene}")
            seen.add(gene)
            chrom, start, end, strand = f[0], int(f[3]), int(f[4]), f[6]
            if chrom not in genome:
                sys.exit(f"GTF 染色体 {chrom} 不在 FASTA 中")
            if strand not in "+-":
                sys.exit(f"{gene} 链方向无效：{strand}")
            # 正链 TSS = GTF start；负链 TSS = GTF end（GTF 为 1-based 闭区间）
            tss0 = start - 1 if strand == "+" else end - 1
            left = max(0, tss0 - FLANK)
            right = min(len(genome[chrom]), tss0 + FLANK + 1)
            seq = genome[chrom][left:right]
            if not seq:
                sys.exit(f"{gene} 的 TSS 超出染色体范围")
            if len(seq) != 2 * FLANK + 1:
                n_trunc += 1
            # 保持基因组正链方向；motif 扫描会同时搜索两条链
            fo.write(f">{gene}\n")
            for i in range(0, len(seq), 80):
                fo.write(seq[i:i + 80] + "\n")
            bed.write(f"{chrom}\t{left}\t{right}\t{gene}\t0\t{strand}\n")
            idmap.write(f"{raw_id}\t{gene}\t{chrom}\t{tss0 + 1}\t{strand}\n")
            n += 1
            lengths[len(seq)] += 1
            chrom_count[chrom] += 1
            strand_count[strand] += 1
            n_bases += seq.count("N")
            total_bases += len(seq)
    tmp.replace(out_fa)

    with open(OUTDIR / "tss_summary.txt", "w") as s:
        s.write(f"genome_fasta\t{fasta}\ntss_gtf\t{gtf}\nflank_bp\t{FLANK}\n")
        s.write(f"genes_written\t{n}\n")
        s.write(f"full_length_{2*FLANK+1}bp\t{lengths[2*FLANK+1]}\n")
        s.write(f"truncated_at_chrom_end\t{n_trunc}\n")
        s.write(f"min_len\t{min(lengths)}\nmax_len\t{max(lengths)}\n")
        s.write(f"N_fraction\t{n_bases/total_bases:.6f}\n")
        s.write("strand\t" + ", ".join(f"{k}:{v}" for k, v in sorted(strand_count.items())) + "\n")
        s.write("genes_per_chrom\n")
        for c in sorted(chrom_count):
            s.write(f"  {c}\t{chrom_count[c]}\n")
    print(f"完成：{n} 个基因，截短 {n_trunc} 个；输出 {out_fa}", flush=True)


if __name__ == "__main__":
    main()
