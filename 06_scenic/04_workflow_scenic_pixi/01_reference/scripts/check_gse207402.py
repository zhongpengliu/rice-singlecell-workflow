"""第 13 步只读复检。核对 GSE207402 三份 OsBZIP 实验峰表和一份 HALO-GST 对照峰表。"""
import argparse
import csv
import gzip
import math

from reference_common import GENOME, GEO_ERRORS, RAW, TABLES, require

SERIES = RAW / "GSE207402"
FOLDERS = {"experiment": "experiments", "control": "controls"}
# GEO 写作 chr1，MSU7 写作 Chr1。只在检查时对应名称，原件不改动。
LENGTHS = {f"chr{i}": GENOME[f"Chr{i}"] for i in range(1, 13)}


def samples():
    with (TABLES / "13_GSE207402_samples.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    proteins = {"GSM6285574": "OsBZIP42", "GSM6285575": "OsBZIP69",
                "GSM6285576": "OsBZIP77", "GSM6285577": "HALO-GST"}
    require(len(rows) == 4 and {r["gsm"]: r["protein"] for r in rows} == proteins,
            "请核对四个 GSM 和对应蛋白。")

    # 第 08 步清单随仓库提供。只核对同一研究的三个矩阵引用，不下载 motif。
    with (TABLES / "08_jaspar_core.tsv").open() as handle:
        jaspar = {r["tf_name"].upper(): r["matrix_id"] for r in csv.DictReader(handle, delimiter="\t")
                  if r["source"] == "GSE207402"}
    for row in rows:
        gsm, protein = row["gsm"], row["protein"]
        require(row["dna_cultivar"] == "Nipponbare", f"{gsm} 的 DNA 品种不符。")
        if gsm == "GSM6285577":
            name = "GSM6285577_Os_HALO-GST_retic_noMulti_GEM_events.narrowPeak.gz"
            require(row["role"] == "control" and row["control_gsm"] == row["jaspar_matrix"] == ".",
                    "HALO-GST 应单独列为阴性对照。")
        else:
            retic = "" if protein == "OsBZIP77" else "_retic"
            name = f"{gsm}_HALO-{protein}{retic}_noMulti_withNeg_GEM_events.narrowPeak.gz"
            require(row["role"] == "experiment" and row["control_gsm"] == "GSM6285577"
                    and row["jaspar_matrix"] == jaspar.get(protein.upper()),
                    f"{gsm} 实验、对照或 JASPAR 来源不符。")
        require(row["peak_file"] == name, f"{gsm} 的 GEO 附件名不符。")
    return rows


def check_peaks(path, row):
    require(path.is_file() and not path.is_symlink(), f"缺少原件或文件是链接 {path}")
    require(path.stat().st_size == int(row["peak_bytes"]), f"{path.name} 压缩文件字节数不符。")
    count = 0
    with gzip.open(path, "rt") as handle:
        for count, line in enumerate(handle, 1):
            fields = line.rstrip("\n").split("\t")
            label = f"{row['gsm']} 第 {count} 行"
            require(len(fields) == 10, f"{label} 应有 10 列。")
            chrom, start, end, name, score, strand, signal, p, q, peak = fields
            start, end, peak = int(start), int(end), int(peak)
            # 本系列 GEM 文件实测为 201 bp，峰顶偏移 100。此规则只用于这四份原件。
            require(0 <= start < end <= LENGTHS.get(chrom, 0) and end - start == 201 and peak == 100
                    and name == f"{chrom[3:]}:{start + peak}", f"{label} 染色体、区间或峰顶异常。")
            require(0 <= int(score) <= 1000 and strand == "."
                    and all(math.isfinite(float(v)) and float(v) >= 0 for v in (signal, p, q)),
                    f"{label} 分值或链方向异常。")
    require(count == int(row["peak_rows"]) and count > 0, f"{row['gsm']} 峰记录数不符。")
    print(f"{row['gsm']}  {row['protein']}  {count:,} 条峰记录")
    return count


def check(folder, rows):
    require(folder.is_dir() and not folder.is_symlink(), f"请检查目录 {folder}")
    require({p.name for p in folder.iterdir()} == set(FOLDERS.values()), "请核对实验和对照目录。")
    for role, subdir in FOLDERS.items():
        group = folder / subdir
        selected = [r for r in rows if r["role"] == role]
        require(group.is_dir() and not group.is_symlink(), f"请检查目录 {group}")
        require({p.name for p in group.iterdir()} == {r["peak_file"] for r in selected},
                f"{subdir} 附件与清单不一致。")
        total = sum(check_peaks(group / r["peak_file"], r) for r in selected)
        print(f"{subdir}  {len(selected)} 份，共 {total:,} 条记录")


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    try:
        check(SERIES, samples())
        print("PASS  GSE207402  3 份实验峰表和 1 份 HALO-GST 阴性对照峰表。")
    except GEO_ERRORS as error:
        raise SystemExit(f"FAIL  GSE207402  {error}")
