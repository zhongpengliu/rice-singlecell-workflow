"""第 09 步只读检查。不给参数时同时检查 narrowPeak 和 bigWig。"""
import argparse
import csv
import gzip
import math
import re
import struct

from reference_common import GENOME, GEO_ERRORS, RAW, TABLES, require

SERIES = RAW / "GSE299004"
SUFFIX = {"narrowPeak": "_peaks.narrowPeak.gz", "bigWig": "_dedup_norm.bw"}


def samples():
    # 复用第 08 步的选择范围，防止把其他物种的 TF 或对照混进来。
    selected = {}
    with (TABLES / "08_GSE299004_rice.tsv").open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            ids = row["geo_samples"].split(",")
            require(len(ids) == int(row["sample_count"]), "第 08 步样本数不符。")
            for gsm in ids:
                require(gsm not in selected, f"第 08 步样本重复 {gsm}")
                selected[gsm] = (row["tf_transcript_id"], row["tf_family"])

    with (TABLES / "09_GSE299004_samples.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    require(len(rows) == len(selected) == 56 and {r["gsm"] for r in rows} == set(selected),
            "第 09 步应与第 08 步的 56 个不同 GSM 完全一致。")
    require(len({r["tf_transcript_id"] for r in rows}) == 23, "预期 23 个水稻 TF 转录本。")
    for row in rows:
        gsm, tf, title = row["gsm"], row["tf_transcript_id"], row["geo_title"]
        require(row["genotype"] == "Nipponbare" and row["tf_source_species"] == "Oryza_sativa_Nipponbare",
                f"{gsm} 的 DNA 或 TF 来源不符。")
        require(re.fullmatch(r"GSM\d+", gsm) and selected[gsm] == (tf, row["tf_family"]),
                f"{gsm} 的 TF 编号或家族与第 08 步不符。")
        require(all(int(row[k + "_bytes"]) > 0 for k in SUFFIX), f"{gsm} 缺少有效的附件大小。")
        require(re.fullmatch(r"LOC_Os\d{2}g\d{5}\.\d+_O_sativa_Nipponbare_DAPi[0-9A-Z]+-ORGi\d+-96P\d+", title)
                and title.startswith(tf + "_") and title.endswith("-" + row["plate_id"]),
                f"{gsm} 的 GEO 标题或实验板编号不符。")
    return rows


def filename(row, kind):
    return row["gsm"] + "_" + row["geo_title"] + SUFFIX[kind]


def check_peaks(path, title):
    # 全文读取也会触发 gzip 自带的完整性检查。原始 score 可以超过 1000。
    count = 0
    with gzip.open(path, "rt") as handle:
        for count, line in enumerate(handle, 1):
            chrom, start, end, name, score, strand, signal, p, q, peak = line.split("\t")
            start, end, peak = int(start), int(end), int(peak)
            require(0 <= start < end <= GENOME[chrom] and (peak == -1 or 0 <= peak < end - start),
                    f"第 {count} 行坐标异常")
            require(name.startswith(title + "_peak_") and strand in (".", "+", "-")
                    and all(math.isfinite(float(v)) for v in (score, signal, p, q)),
                    f"第 {count} 行峰名、方向或数值异常")
    require(count > 0, "峰文件为空。")
    return count


def check_bigwig(path):
    # 仅针对本系列的 bigWig v4。读取文件标识和单层染色体索引，不展开信号。
    with path.open("rb") as handle:
        magic, version, zooms, chroms, data, index = struct.unpack("<IHHQQQ", handle.read(32))
        require(magic == 0x888FFC26 and version == 4 and 64 <= chroms < data < index < path.stat().st_size,
                "bigWig 文件头或索引偏移异常。")
        handle.seek(-4, 2)
        require(handle.read(4) == struct.pack("<I", magic), "bigWig 文件末尾异常。")
        handle.seek(chroms)
        tree, block, keysize, valsize, total, reserved = struct.unpack("<IIIIQQ", handle.read(32))
        leaf, unused, n = struct.unpack("<BBH", handle.read(4))
        require(tree == 0x78CA8C91 and leaf == 1 and n == total == 14 and valsize == 8 and 1 <= keysize <= 32,
                "bigWig 染色体索引与本版不符。")
        lengths = {}
        for _ in range(n):
            key = handle.read(keysize).rstrip(b"\0").decode()
            chrom_id, length = struct.unpack("<II", handle.read(8))
            lengths[key] = length
        require(lengths == GENOME, "bigWig 的序列名称或长度与 MSU7 不符。")


def check_file(path, row, kind):
    try:
        require(path.is_file() and not path.is_symlink(), "缺少原件或路径为链接。")
        size = int(row[kind + "_bytes"])
        require(path.stat().st_size == size, f"应为 {size} 字节，实读 {path.stat().st_size} 字节。")
        if kind == "narrowPeak":
            return check_peaks(path, row["geo_title"])
        check_bigwig(path)
        return 0
    except GEO_ERRORS as error:
        raise ValueError(f"{path.name}  {error}") from error


def check_group(kind, rows):
    folder = SERIES / kind
    require(folder.is_dir() and not folder.is_symlink(), f"缺少正式目录 {folder} 或目录是链接。")
    extra = {p.name for p in folder.iterdir()} - {filename(r, kind) for r in rows}
    require(not extra, f"{folder} 有清单外文件 {sorted(extra)[:3]}")
    peaks = sum(check_file(folder / filename(r, kind), r, kind) for r in rows)
    size = sum(int(r[kind + "_bytes"]) for r in rows)
    detail = f"，{peaks:,} 条峰记录" if kind == "narrowPeak" else "，每份含 14 条 MSU7 序列"
    print(f"PASS  {kind}  {len(rows)} 份，{size:,} 字节{detail}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kind", nargs="?", choices=SUFFIX)
    kind = parser.parse_args().kind
    try:
        rows = samples()
        for group in ([kind] if kind else SUFFIX):
            check_group(group, rows)
        if kind is None:
            print("PASS  GSE299004  56 个日本晴样本，23 个 TF，112 份 GEO 附件。")
    except GEO_ERRORS as error:
        raise SystemExit(f"FAIL  {error}")
