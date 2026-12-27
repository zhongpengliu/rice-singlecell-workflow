"""第 16 步共用的 MSU7 原件读取和列名。这里只读输入，不计算 TSS。"""
import gzip
import zlib
from collections import namedtuple
from pathlib import Path
from urllib.parse import unquote

DATABASE = Path(__file__).resolve().parents[1]
RAW = DATABASE.parent / "01_reference/raw"
OUTPUT = DATABASE / "gene_annotation"
GFF = RAW / "msu7/osa1_r7.all_models.gff3.gz"
ERRORS = (OSError, EOFError, ValueError, KeyError, IndexError, zlib.error)

Gene = namedtuple("Gene", "chrom start end strand annotation")
Transcript = namedtuple("Transcript", "gene_id chrom start end strand")

# TSV 坐标从 1 开始并包含两端。BED 另按 0 起点、右端不含的规则写出。
GENE_COLUMNS = ("gene_id chrom start_1based end_1based strand transcript_count tss_count "
                "te_transcript_count representative_transcript_id representative_tss_1based annotation").split()
TRANSCRIPT_COLUMNS = ("transcript_id gene_id chrom start_1based end_1based strand tss_1based "
                      "tss_id is_representative is_te_related annotation").split()
TSS_COLUMNS = ("tss_id gene_id chrom tss_1based strand transcript_count te_transcript_count "
               "has_representative transcript_ids").split()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def fasta_lengths(path):
    # 只保留标题首字段和长度，不去掉转录本后缀，也不把整条染色体载入内存。
    lengths = {}
    with gzip.open(path, "rb") as handle:
        for line in handle:
            if line.startswith(b">"):
                name = line[1:].split()[0].decode()
                require(name not in lengths, f"{path.name} 编号重复 {name}")
                lengths[name] = 0
            elif lengths:
                lengths[name] += len(line.strip())
            else:
                raise ValueError(f"{path.name} 缺少 FASTA 标题。")
    require(lengths and min(lengths.values()) > 0, f"{path.name} 有空序列或不是 FASTA。")
    return lengths


def read_inputs():
    # 08 提供未掩蔽组装、官方 gene 边界和 mRNA 从属关系。
    lengths = fasta_lengths(RAW / "msu7/osa1_r7.asm.fa.gz")
    chroms = [f"Chr{i}" for i in range(1, 13)] + ["ChrUn", "ChrSy"]
    require(list(lengths) == chroms and sum(lengths.values()) == 374471240, "请核对第 08 步完整组装。")
    genes, transcripts = {}, {}
    with gzip.open(GFF, "rt") as handle:
        require(handle.readline().strip() == "##gff-version 3", "请核对第 08 步 GFF3 文件头。")
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            chrom, source, kind, left, right, _, strand, _, text = line.rstrip().split("\t")
            if kind not in ("gene", "mRNA"):
                continue
            fields = dict(item.split("=", 1) for item in text.split(";") if "=" in item)
            key = fields["ID"]
            start, end = int(left), int(right)
            require(source == "MSU_osa1r7" and strand in ("+", "-") and 1 <= start <= end <= lengths[chrom],
                    f"{key} 的注释版本、链或坐标异常。")
            require(key and key not in genes and key not in transcripts, f"GFF3 编号为空或重复 {key}")
            if kind == "gene":
                genes[key] = Gene(chrom, start, end, strand, unquote(fields["Note"]))
            else:
                transcripts[key] = Transcript(fields["Parent"], chrom, start, end, strand)

    require(len(genes) == 55986 and len(transcripts) == 66338, "请核对 MSU7 全部模型注释的版本。")
    require({t.gene_id for t in transcripts.values()} == genes.keys(), "mRNA 的 Parent 与 gene 集合不符。")
    for key, t in transcripts.items():
        g = genes[t.gene_id]
        require(g.chrom == t.chrom and g.strand == t.strand and g.start <= t.start <= t.end <= g.end,
                f"{key} 不在所属基因 {t.gene_id} 的同链区间内。")

    # 11 给出每个模型的功能描述，保留完整文本。
    functions = {}
    with gzip.open(RAW / "msu7_proteins/osa1_r7.all_models.functional_annotation.txt.gz", "rt") as handle:
        require(handle.readline().strip() == "model\tannotation", "第 11 步功能注释表头异常。")
        for line in handle:
            key, note = line.rstrip("\r\n").split("\t")
            require(key not in functions and note, f"第 11 步功能注释异常 {key}")
            functions[key] = note
    require(functions.keys() == transcripts.keys(), "第 11 步功能注释与 mRNA 编号不一致。")

    # 15 按模型完整编号标记。一个基因可以同时有代表模型和 TE 相关模型。
    models = RAW / "msu7_models"
    reps = set(fasta_lengths(models / "osa1_r7.gene_models.repr.cdna.fa.gz"))
    proteins = set(fasta_lengths(models / "osa1_r7.gene_models.repr.pep.fa.gz"))
    te = set(fasta_lengths(models / "osa1_r7.te_related_models.pep.fa.gz"))
    require(reps == proteins and len(reps) == 39049 and len(te) == 17272 and reps.isdisjoint(te)
            and (reps | te) <= transcripts.keys(), "第 15 步模型编号、数量或关联异常。")
    require(len({transcripts[t].gene_id for t in reps}) == len(reps), "同一基因出现多个代表模型。")
    return lengths, genes, transcripts, functions, reps, te
