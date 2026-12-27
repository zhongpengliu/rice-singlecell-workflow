"""第 24 步。按正式筛选库的两张注释表生成 TF 名单，统计第 17 步所有候选基因的覆盖情况。"""
import argparse
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd
import pyarrow.feather as feather

DB = Path(__file__).resolve().parents[1]
LIB = DB / "cistarget_filtered"
OUT = DB / "database_validation"


def read_pairs(path, count):
    pairs = pd.read_csv(path, sep="\t", dtype=str)
    if len(pairs) != count or pairs.duplicated(["gene_id", "motif_id"]).any():
        raise ValueError(f"配对缺失或重复，请检查 {path}")
    return pairs


def coverage():
    # 每个 MSU7 基因保留一行。把没有 motif 的基因也计入分母。
    genes = pd.read_csv(DB / "tf_mapping/tf_genes.tsv", sep="\t", dtype=str)
    genes = genes.set_index("gene_id", verify_integrity=True).sort_index()
    result = genes[["is_planttfdb", "planttfdb_families", "dap_sources"]].copy()
    plant = (DB / "tf_mapping/planttfdb_tfs.txt").read_text().splitlines()
    if len(genes) != 2072 or list(genes.index[genes.is_planttfdb == "1"]) != plant:
        raise ValueError("请核对第 17 步的 TF 基因表和 PlantTFDB 名单。")

    pairs = read_pairs(DB / "motifs/tf_motif_pairs.tsv", 10569)
    selected = read_pairs(DB / "motif_selection/selected_pairs.tsv", 9873)
    main = pd.read_csv(LIB / "motif_annotations.tbl", sep="\t", dtype=str)
    lab = pd.read_csv(LIB / "motif_annotations_experimental.tbl", sep="\t", dtype=str)
    ranks = LIB / "MSU7_TSS_up2000_down500.variable.genes_vs_motifs.rankings.feather"
    motifs = feather.read_table(ranks, columns=["motifs"])["motifs"].to_pylist()
    if len(motifs) != 1330 or sorted(set(main["#motif_id"])) != motifs:
        raise ValueError("请复检第 23 步的排名库及主注释表。")
    kept = selected[selected.motif_id.isin(motifs)]
    grades = main.description.str.extract(r"^grade=([ABC]) ", expand=False)
    actual = list(zip(main["#motif_id"], main.gene_name, grades))
    expected = list(zip(kept.motif_id, kept.gene_id, kept.grade))
    if (not set(pairs.gene_id) <= set(genes.index) or actual != expected
            or len(main) != 9866 or len(lab) != 55
            or not lab.equals(main[grades.isin(["A", "B"])].reset_index(drop=True))):
        raise ValueError("候选基因、入选配对或两张注释表不一致。")

    # 各步计数单位是唯一 TF–motif 配对。按 A、B、C 的顺序取最高证据等级。
    result["pairs_19"] = pairs.gene_id.value_counts()
    result["pairs_20"] = selected.gene_id.value_counts()
    for grade in "ABC":
        result[grade + "_pairs"] = main.loc[grades == grade, "gene_name"].value_counts()
    counts = ["pairs_19", "pairs_20", "A_pairs", "B_pairs", "C_pairs"]
    result[counts] = result[counts].fillna(0).astype(int)
    result["motifs"] = result.A_pairs + result.B_pairs + result.C_pairs
    # 从最早的缺口开始，按实际通过的阶段更新。高等级覆盖低等级。
    result["status"] = "no_pair_19"
    result.loc[result.pairs_19 > 0, "status"] = "excluded_20"
    result.loc[result.pairs_20 > 0, "status"] = "removed_23"
    for grade in "CBA":
        result.loc[result[grade + "_pairs"] > 0, "status"] = grade
    return result, main


def summarize(data, main):
    groups = {"all": data, "PlantTFDB": data[data.is_planttfdb == "1"],
              "outside_PlantTFDB": data[data.is_planttfdb == "0"],
              "DAP_all": data[data.dap_sources != "."]}
    for source, subset in groups["DAP_all"].groupby("dap_sources"):
        groups[source] = subset
    rows = []
    for name, group in groups.items():
        hits = int((group.motifs > 0).sum())
        motifs = main.loc[main.gene_name.isin(group.index), "#motif_id"].nunique()
        rows.append([name, len(group), hits, f"{100 * hits / len(group):.2f}",
                     group.status.isin(["A", "B"]).sum(), (group.status == "C").sum(),
                     (group.status == "no_pair_19").sum(), (group.status == "excluded_20").sum(),
                     (group.status == "removed_23").sum(), motifs, group.motifs.sum(),
                     group.A_pairs.sum(), group.B_pairs.sum(), group.C_pairs.sum()])
    return pd.DataFrame(rows, columns=[
        "group", "candidates", "annotated", "coverage_pct", "experimental", "indirect_only",
        "no_pair_19", "excluded_20", "removed_23", "motifs", "pairs", "A_pairs", "B_pairs", "C_pairs"])


def main():
    if OUT.exists() or OUT.is_symlink():
        raise ValueError(f"{OUT} 已存在，停止。请运行 check_database_validation.py。")
    data, table = coverage()
    summary = summarize(data, table)
    # 两份单列名单均无表头。四份结果写齐后再一起移入新目录。
    with TemporaryDirectory(dir=DB, prefix=".validation-") as tmp:
        folder = Path(tmp) / "database_validation"
        folder.mkdir()
        data.index[data.motifs > 0].to_series().to_csv(folder / "annotated_tfs.txt", index=False, header=False)
        data.index[data.status.isin(["A", "B"])].to_series().to_csv(
            folder / "experimental_tfs.txt", index=False, header=False)
        data.to_csv(folder / "tf_coverage.tsv", sep="\t")
        summary.to_csv(folder / "database_summary.tsv", sep="\t", index=False)
        subprocess.run(["mv", "-nT", folder, OUT], check=True)
        if folder.exists():
            raise ValueError(f"{OUT} 已存在，未覆盖。")
    print(summary.iloc[:, :6].to_string(index=False))
    print(f"PASS  24  请查看 {OUT}/database_summary.tsv，再单独复检名单。")


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    try:
        main()
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as error:
        raise SystemExit(f"FAIL  24  {error}")
