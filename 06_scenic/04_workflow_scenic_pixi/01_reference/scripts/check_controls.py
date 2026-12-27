"""只读检查第 10 步的同板对应关系和 20 份阴性对照 bigWig。"""
import argparse
import csv
import re
from collections import Counter, defaultdict

from check_dap import SERIES, check_file, filename, samples
from reference_common import GEO_ERRORS, TABLES, require

CONTROLS = SERIES / "controls"


def controls():
    # 第 09 步的 56 个样本决定板号。这里读取清单，不需要先下载正样本。
    positive = {r["gsm"]: r for r in samples()}
    plates = Counter(r["plate_id"] for r in positive.values())
    with (TABLES / "10_GSE299004_controls.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    require(len(rows) == len({r["gsm"] for r in rows}) == 20, "应有 20 个不同的阴性对照。")
    require(len({r["sra_experiment"] for r in rows}) == 20, "对照的 SRX 编号重复。")
    by_plate = defaultdict(list)
    for row in rows:
        gsm, plate = row["gsm"], row["plate_id"]
        sid = row["multidap_sample_id"]
        require(row["tf_id"] == "negative_control" and row["genotype"] == "Nipponbare",
                f"{gsm} 的对照类型或品种不符。")
        require(plate in plates and gsm not in positive and re.fullmatch(r"GSM\d+", gsm)
                and re.fullmatch(r"SRX\d+", row["sra_experiment"]), f"{gsm} 的板号或登录号异常。")
        title = "Control_TF_DNA_O_sativa_Nipponbare_" + sid.replace("-", "-ORGi5010-")
        require(re.fullmatch(r"DAPi\d{3}[A-H](0[1-9]|1[0-2])-96P\d+", sid) and sid.endswith("-" + plate)
                and row["geo_title"] == title and int(row["bigWig_bytes"]) > 0,
                f"{gsm} 的孔位、GEO 标题或附件大小异常。")
        by_plate[plate].append(gsm)

    # 按 GEO 公开的实际数量核对，不能假定每板恰好 4 个对照。
    counts = {p: (plates[p], len(by_plate[p])) for p in plates}
    require(counts == {"96P354": (11, 3), "96P358": (10, 5), "96P361": (12, 3),
                       "96P364": (10, 5), "96P247": (13, 4)}, "各板的样本数或对照数与 GEO 不符。")

    with (TABLES / "10_GSE299004_sample_controls.tsv").open() as handle:
        links = list(csv.DictReader(handle, delimiter="\t"))
    require(len(links) == 56 and {r["sample_gsm"] for r in links} == set(positive),
            "对应表必须完整覆盖第 09 步的 56 个样本，每个样本一行。")
    for link in links:
        gsm = link["sample_gsm"]
        sample = positive[gsm]
        plate = sample["plate_id"]
        require(link["plate_id"] == plate and link["tf_transcript_id"] == sample["tf_transcript_id"],
                f"{gsm} 的板号或 TF 与第 09 步不符。")
        require(int(link["control_count"]) == len(by_plate[plate])
                and sorted(link["control_gsms"].split(",")) == sorted(by_plate[plate]),
                f"{gsm} 应列出 {plate} 全部且仅限同板的对照，每个对照一次。")
    return rows


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    try:
        rows = controls()
        print("PASS  56 个样本，5 块实验板，20 个同板阴性对照。")
        require(CONTROLS.is_dir() and not CONTROLS.is_symlink(), f"请检查对照目录 {CONTROLS}")
        extra = {p.name for p in CONTROLS.iterdir()} - {filename(r, "bigWig") for r in rows}
        require(not extra, f"对照目录有清单外文件 {sorted(extra)[:3]}")
        for row in rows:
            check_file(CONTROLS / filename(row, "bigWig"), row, "bigWig")
        size = sum(int(r["bigWig_bytes"]) for r in rows)
        print(f"PASS  controls  {len(rows)} 份 bigWig，{size:,} 字节，每份含 14 条 MSU7 序列。")
    except GEO_ERRORS as error:
        raise SystemExit(f"FAIL  controls  {error}")
