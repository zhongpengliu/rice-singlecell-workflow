#!/usr/bin/env python3
"""将误标为 region 的基因排名库安全标记为 gene 库，不重新扫描 motif。"""

import argparse
import os
import shutil
import sys
from pathlib import Path


def fasta_gene_ids(path):
    genes = []
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                genes.append(line[1:].split()[0])
    if not genes or len(genes) != len(set(genes)):
        raise ValueError("FASTA 的基因 ID 为空或不唯一")
    return set(genes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scenic-dir", type=Path, required=True)
    args = parser.parse_args()

    scenic_dir = args.scenic_dir
    reference = scenic_dir / "reference"
    prefix = "Rice_gene_tss_updown3k"
    source = reference / f"{prefix}.regions_vs_motifs.rankings.feather"
    target = reference / f"{prefix}.genes_vs_motifs.rankings.feather"
    fasta = reference / f"{prefix}.fasta"
    motif_list = reference / "Rice_cisbp_motifs_list.txt"
    tool_dir = scenic_dir / "tools" / "create_cisTarget_databases"
    sys.path.insert(0, str(tool_dir))
    from cistarget_db import CisTargetDatabase, DatabaseTypes

    for path in (source, fasta, motif_list):
        if not path.is_file() or path.stat().st_size == 0:
            raise FileNotFoundError(f"缺少非空输入文件：{path}")
    if target.exists():
        raise FileExistsError(f"目标文件已存在，未覆盖：{target}")

    db_type, ids, motifs = (
        CisTargetDatabase.get_all_region_or_gene_ids_and_motif_or_track_ids_from_db(
            str(source)
        )
    )
    if db_type != DatabaseTypes.RANKINGS_DB_REGIONS_VS_MOTIFS:
        raise ValueError(f"源文件不是预期的 region 排名库：{db_type}")

    fasta_ids = fasta_gene_ids(fasta)
    if set(ids.ids) != fasta_ids:
        raise ValueError(
            f"数据库 ID 与 FASTA 基因 ID 不一致：数据库 {len(ids)} 个，"
            f"FASTA {len(fasta_ids)} 个；不能直接转换"
        )
    expected_motifs = {
        line.strip() for line in motif_list.read_text(encoding="utf-8").splitlines()
        if line.strip()
    }
    if set(motifs.ids) != expected_motifs:
        raise ValueError("数据库 motif ID 与 motif 列表不一致；不能直接转换")

    # 这个库的 55,986 个“region”列就是 FASTA 中一一对应的基因 ID。
    # 源文件的行索引列仍是 motifs；改为 gene 库只需改变文件名中的类型标记。
    # 复制保留全部排名数值和原始文件，不重新计算，也不覆盖已有目标。
    temporary = target.with_suffix(".feather.partial")
    if temporary.exists():
        raise FileExistsError(f"上次留下临时文件，请先检查：{temporary}")
    try:
        shutil.copyfile(source, temporary)
        os.rename(temporary, target)
        new_type, new_ids, new_motifs = (
            CisTargetDatabase.get_all_region_or_gene_ids_and_motif_or_track_ids_from_db(
                str(target)
            )
        )
        if (new_type != DatabaseTypes.RANKINGS_DB_GENES_VS_MOTIFS
                or set(new_ids.ids) != fasta_ids
                or set(new_motifs.ids) != expected_motifs):
            raise ValueError("转换后复核失败，请勿将该文件用于 pySCENIC")
    except Exception:
        if target.exists():
            target.unlink()  # 目标由本脚本新建；验证失败时撤销这次生成。
        raise
    finally:
        if temporary.exists():
            temporary.unlink()

    print(f"完成：{target}")
    print(f"基因：{len(new_ids)}；motif：{len(new_motifs)}")
    print("排名值未改变；原 region 文件仍保留。")


if __name__ == "__main__":
    main()
