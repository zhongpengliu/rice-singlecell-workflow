"""第 16 步。标准化日本晴 MSU7 注释，完成后查看 02_database/gene_annotation/。"""
import argparse
import subprocess
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from msu7_inputs import (DATABASE, ERRORS, GENE_COLUMNS, OUTPUT, TRANSCRIPT_COLUMNS,
                         TSS_COLUMNS, read_inputs, require)


def write_row(handle, *fields):
    handle.write("\t".join(map(str, fields)) + "\n")


def standardize(folder):
    lengths, genes, transcripts, functions, reps, te = read_inputs()
    order = {chrom: i for i, chrom in enumerate(lengths)}

    # 每个转录本只属于一个基因。正链取左端，负链取右端。
    members = defaultdict(list)
    sites = defaultdict(list)
    tss = {}
    for tid in sorted(transcripts):
        tr = transcripts[tid]
        pos = tr.start if tr.strand == "+" else tr.end
        tss[tid] = pos
        members[tr.gene_id].append(tid)
        sites[tr.gene_id, pos].append(tid)
    require(len(sites) == 59772, "基因与转录起点的组合数不符，请核对 MSU7 版本。")

    with (folder / "chrom.sizes").open("x") as sizes:
        for chrom, length in lengths.items():
            write_row(sizes, chrom, length)

    # 基因表沿用 gene 区间。缺少官方代表模型时写点号，不用 .1 代替。
    gene_ids = sorted(genes, key=lambda g: (order[genes[g].chrom], genes[g].start, genes[g].end, g))
    with (folder / "genes.tsv").open("x") as loci, (folder / "transcripts.tsv").open("x") as models:
        write_row(loci, *GENE_COLUMNS)
        write_row(models, *TRANSCRIPT_COLUMNS)
        for gid in gene_ids:
            gene = genes[gid]
            ids = members[gid]
            rep = next((tid for tid in ids if tid in reps), ".")
            write_row(loci, gid, gene.chrom, gene.start, gene.end, gene.strand, len(ids),
                      len({tss[t] for t in ids}), sum(t in te for t in ids),
                      rep, tss.get(rep, "."), gene.annotation)
            for tid in ids:
                tr = transcripts[tid]
                write_row(models, tid, gid, tr.chrom, tr.start, tr.end, tr.strand, tss[tid],
                          f"{gid}__TSS_{tss[tid]}", int(tid in reps), int(tid in te), functions[tid])

    # 只合并同一基因的同一位置。两个基因即使坐标相同也各保留一行。
    keys = sorted(sites, key=lambda k: (order[genes[k[0]].chrom], k[1], k[0]))
    with (folder / "tss.tsv").open("x") as table, (folder / "tss.bed").open("x") as bed:
        write_row(table, *TSS_COLUMNS)
        for gid, pos in keys:
            gene = genes[gid]
            ids = sites[gid, pos]
            name = f"{gid}__TSS_{pos}"
            write_row(table, name, gid, gene.chrom, pos, gene.strand, len(ids),
                      sum(t in te for t in ids), int(any(t in reps for t in ids)), ",".join(ids))
            # 单碱基 BED6 区间为 [pos-1, pos)，第 5 列为占位分数。
            write_row(bed, gene.chrom, pos - 1, pos, name, 0, gene.strand)
    print(f"{len(genes):,} 个基因，{len(transcripts):,} 个转录本，{len(sites):,} 个基因与起点组合。")


def main():
    require(not OUTPUT.exists() and not OUTPUT.is_symlink(), f"{OUTPUT} 已存在，停止。请运行 check_annotation.py。")
    # 五个文件全部写完后再发布，另一任务抢先创建目录时也不覆盖。
    with TemporaryDirectory(dir=DATABASE, prefix=".annotation-") as tmp:
        folder = Path(tmp) / "gene_annotation"
        folder.mkdir()
        standardize(folder)
        subprocess.run(["mv", "-nT", folder, OUTPUT], check=True)
        require(not folder.exists(), f"{OUTPUT} 已存在，未覆盖。")
    print(f"PASS  16  已写入 {OUTPUT}，请单独运行 check_annotation.py。")


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    try:
        main()
    except ERRORS + (subprocess.CalledProcessError,) as error:
        raise SystemExit(f"FAIL  16  {error}")
