"""第 12 步只读复检。核对 GSE266156 样本来源、共享对照和两份原始峰表。"""
import argparse
import csv
import gzip
import math

from reference_common import GENOME, GEO_ERRORS, RAW, TABLES, require

SERIES = RAW / "GSE266156"
SOFT = "GSE266156_family.soft.gz"
RUNS = "PRJNA1106022_runs.tsv"


def samples():
    with (TABLES / "12_GSE266156_samples.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    titles = {"GSM8241617": "SYZ1", "GSM8241618": "SYZ2", "GSM8241619": "DZZ"}
    require(len(rows) == 3 and {r["gsm"]: r["geo_title"] for r in rows} == titles,
            "应为 SYZ1、SYZ2 和 DZZ 三个不同的 GEO 样本。")
    for row in rows:
        title = row["geo_title"]
        require(row["dna_cultivar"] == "Nipponbare", f"{title} 的 DNA 品种不符。")
        if title == "DZZ":
            require(row["role"] == "control" and row["protein"] == "GFP-Halo"
                    and all(row[k] == "." for k in ["control_gsm", "peak_file", "peak_bytes", "peak_rows"]),
                    "DZZ 是共享的 GFP-Halo 对照，没有单独的峰表。")
        else:
            expected = f"GSE266156_19673-2-{title}_vs_19673-2-DZZ.peaks.xls.gz"
            require(row["role"] == "experiment" and row["protein"] == "OsWRKY11-Halo"
                    and row["control_gsm"] == "GSM8241619" and row["peak_file"] == expected,
                    f"{title} 的蛋白、对照或峰表文件名不符。")
    return rows


def check_sources(folder, rows):
    # GEO 的品种证据写在 DNA 提取说明里。ENA 通过 SRX 关联到具体 SRR。
    with gzip.open(folder / SOFT, "rt") as handle:
        series, *blocks = handle.read().split("^SAMPLE = ")
    geo = {b.partition("\n")[0]: b for b in blocks}
    require("^SERIES = GSE266156\n" in series and "GFP-Halo was used as a control" in series
            and "OsWRKY11-Halo" in series and len(blocks) == len(geo) == 3, "请核对 GEO 系列和对照。")
    with (folder / RUNS).open(newline="") as handle:
        records = list(csv.DictReader(handle, delimiter="\t"))
    ena = {r["experiment_accession"]: r for r in records}
    require(len(records) == len(ena) == len({r["run_accession"] for r in records}) == 3,
            "ENA 记录应包含三个不同的实验和测序运行编号。")
    for row in rows:
        gsm, title, srx = row["gsm"], row["geo_title"], row["sra_experiment"]
        text = geo[gsm]
        require(f"!Sample_title = {title}\n" in text and "DNA library (200~800 bp) prepared from Nipponbare" in text
                and "rice.uga.edu, version 7.0" in text and "Library strategy: DAP-seq" in text
                and f"/biosample/{row['biosample']}\n" in text and f"?term={srx}\n" in text,
                f"{gsm} 样本说明、品种、组装或来源编号不符。")
        run = ena[srx]
        require(run["study_accession"] == "PRJNA1106022" and run["sample_accession"] == row["biosample"]
                and run["run_accession"] == row["sra_run"] and run["library_layout"] == "PAIRED"
                and f"{gsm}: {title} " in run["experiment_title"], f"{gsm} 的 ENA 编号或标题不符。")
        if row["role"] == "experiment":
            require("/" + row["peak_file"] + "\n" in series, f"{title} 峰表未见于 GEO。")
    print("GEO 与 ENA 对应一致，SYZ1、SYZ2 和共享对照 DZZ 的 DNA 均为日本晴。")


def check_table(folder, row):
    # .xls.gz 解压后是制表符分隔的文本。MACS 的 XLS 坐标从 1 开始，包含两端。
    path = folder / row["peak_file"]
    title = row["geo_title"]
    require(path.stat().st_size == int(row["peak_bytes"]), f"{title} 压缩文件字节数不符。")
    header = "chr start end length abs_summit pileup -log10(pvalue) fold_enrichment -log10(qvalue) name".split()
    count = above = 0
    with gzip.open(path, "rt") as handle:
        table = csv.reader(handle, delimiter="\t")
        require(next(table, []) == header, f"{title} 峰表表头不符。")
        for count, fields in enumerate(table, 1):
            label = f"{title} 第 {count} 条峰"
            require(len(fields) == 10, f"{label} 列数不符。")
            start, end, length, summit = map(int, fields[1:5])
            require(1 <= start <= summit <= end <= GENOME.get(fields[0], 0) and length == end - start + 1,
                    f"{label} 坐标、长度或峰顶异常。")
            values = list(map(float, fields[5:9]))
            require(all(math.isfinite(x) and x >= 0 for x in values)
                    and fields[9] == f"19673-2-{title}_vs_19673-2-DZZ_peak_{count}",
                    f"{label} 数值或峰名异常。")
            # 仅提示表内 q 值与提交说明的差异，原件不做过滤。
            above += values[3] < -math.log10(0.05)
    require(count == int(row["peak_rows"]) and count > 0, f"{title} 峰记录条数不符。")
    print(f"{title} vs DZZ  {count:,} 条峰记录，其中 {above:,} 条按第 9 列换算 q > 0.05。")
    return count


def check(folder, rows):
    expected = {SOFT, RUNS} | {r["peak_file"] for r in rows if r["role"] == "experiment"}
    require(folder.is_dir() and not folder.is_symlink(), f"请检查原件目录 {folder}")
    require({p.name for p in folder.iterdir()} == expected, f"{folder} 文件与清单不一致。")
    for name in expected:
        require((folder / name).is_file() and not (folder / name).is_symlink(), f"请检查 {name}")
    check_sources(folder, rows)
    total = sum(check_table(folder, r) for r in rows if r["role"] == "experiment")
    print(f"注意  原表共 {total:,} 条记录，未按 q 值筛选，未合并两份峰表。")


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    try:
        check(SERIES, samples())
        print("PASS  GSE266156  3 个样本，2 份来源文件，2 份峰表。")
    except GEO_ERRORS as error:
        raise SystemExit(f"FAIL  GSE266156  {error}")
