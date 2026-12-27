"""第 22 步只读复检。独立核对配对、原始证据和两份 .tbl，可用 pySCENIC 0.12.1 实际读回。"""
import argparse
import csv
from collections import Counter, defaultdict
from importlib.metadata import version

from selection_inputs import DATABASE, ERRORS, OUTPUT as INPUT, require

OUTPUT = DATABASE / "motif_annotations"
MAIN = OUTPUT / "motif_annotations.tbl"
EXPERIMENT = OUTPUT / "motif_annotations_experimental.tbl"
HEADER = "#motif_id\tgene_name\tmotif_similarity_qvalue\torthologous_identity\tdescription\n"


def records(path):
    with path.open() as f:
        yield from csv.DictReader(f, delimiter="\t")


def rebuild():
    # 不使用处理脚本的决策表。从第 19 步逐条证据重新归组，实验材料按第 20 步来源明细核对。
    sources, types = defaultdict(set), defaultdict(set)
    for row in records(DATABASE / "motifs/tf_motif_evidence.tsv"):
        if row["relation_status"] == "linked":
            key = row["motif_id"], row["gene_id"]
            sources[key].add(row["source"])
            types[key].add(row["evidence_type"])

    lab = {}
    for row in records(INPUT / "experimental_sources.tsv"):
        key = row["motif_id"], row["gene_id"]
        basis = row["dna_context"]
        grade = {"Nipponbare_DNA": "A", "PBM": "B", "Arabidopsis_DNA": "B"}[basis]
        require(row["grade"] == grade and lab.get(key, basis) == basis,
                f"第 20 步实验来源冲突 {key}")
        lab[key] = basis
    require(Counter(lab.values()) == {"Nipponbare_DNA": 3, "PBM": 51, "Arabidopsis_DNA": 1}
            and len({g for m, g in lab}) == 28, "请复检第 20 步实验来源。")

    indirect = {"cisbp_inferred": "inferred", "planttfdb_transfer": "transfer",
                "cisbp_inferred|planttfdb_transfer": "inferred_and_transfer"}
    descriptions = {}
    for row in records(INPUT / "selected_pairs.tsv"):
        key = row["motif_id"], row["gene_id"]
        source = "|".join(sorted(sources[key]))
        evidence = "|".join(sorted(types[key]))
        require(key not in descriptions and source and evidence, f"重复配对或来源缺失 {key}")
        if key in lab:
            basis = lab[key]
            grade = "A" if basis == "Nipponbare_DNA" else "B"
            require(evidence not in indirect, f"实验配对缺少实验记录 {key}")
        else:
            grade, basis = "C", indirect[evidence]
            require(row["is_planttfdb"] == "1", f"间接配对不在名单内 {key}")
        require((grade, basis) == (row["grade"], row["evidence_basis"]), f"等级或证据不符 {key}")
        descriptions[key] = " ".join(["grade=" + grade, "basis=" + basis, "sources=" + source,
                                      "evidence=" + evidence, "metrics=compatibility_only"])

    names = (DATABASE / "clusterbuster/motifs.txt").read_text().splitlines()
    require(len(names) == 1331 and sorted({m for m, g in descriptions}) == names,
            "第 21 步清单与入选配对不一致。")
    require(len(descriptions) == 9873 and len({g for m, g in descriptions}) == 771
            and lab.keys() <= descriptions.keys(), "主表或实验子集范围不符。")
    return descriptions, {key: descriptions[key] for key in lab}


def check_file(path, expected, test_pyscenic):
    require(path.is_file() and not path.is_symlink(), f"需要普通文件 {path}")
    keys = sorted(expected)
    with path.open(newline="") as f:
        require(f.readline() == HEADER, f"{path.name} 表头或列顺序有误。")
        for n, (mid, gene) in enumerate(keys, 2):
            fields = [mid, gene, "0.0", "1.0", expected[mid, gene]]
            require(f.readline() == "\t".join(fields) + "\n", f"{path.name} 第 {n} 行不符 {mid} {gene}")
        require(not f.read(1), f"{path.name} 有多余记录。")

    if test_pyscenic:
        # 默认过滤后，pySCENIC 返回 (TF, MotifID) 索引，顺序与文件前两列相反。
        from pyscenic.utils import load_motif_annotations
        table = load_motif_annotations(str(path))
        require(table.index.is_unique and list(table.index.names) == ["TF", "MotifID"]
                and list(table.index) == [(g, m) for m, g in keys], f"pySCENIC 读回配对异常 {path.name}")
        require((table["MotifSimilarityQvalue"] == 0).all() and (table["OrthologousIdentity"] == 1).all()
                and table["Annotation"].tolist() == [expected[k] for k in keys],
                f"pySCENIC 读回数值或注释异常 {path.name}")
        print(f"pySCENIC 0.12.1 默认筛选后 {path.name} 保留 {len(table):,} 对。")


def check(test_pyscenic):
    require(OUTPUT.is_dir() and not OUTPUT.is_symlink() and set(OUTPUT.iterdir()) == {MAIN, EXPERIMENT},
            f"请检查结果目录 {OUTPUT}，应仅含两份 .tbl。")
    if test_pyscenic:
        require(version("pyscenic") == "0.12.1", "请检查第 05 步锁定的 pySCENIC 版本。")
    main, experimental = rebuild()
    check_file(MAIN, main, test_pyscenic)
    check_file(EXPERIMENT, experimental, test_pyscenic)
    print("PASS  22  主表 9,873 对，1,331 个矩阵，771 个基因。实验来源表 55 对，28 个基因。")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--test-pyscenic", action="store_true", help="在 pyscenic 环境用官方函数读回两张表")
    args = parser.parse_args()
    try:
        check(args.test_pyscenic)
    except ImportError as error:
        raise SystemExit(f"FAIL  22  请在第 05 步 pyscenic 环境运行读回测试。{error}")
    except ERRORS as error:
        raise SystemExit(f"FAIL  22  {error}")
