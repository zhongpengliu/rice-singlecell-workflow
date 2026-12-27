"""第 23 步只读复检。核对完整库，可加 --filtered 检查筛选结果，--test-pyscenic 验证实际读回。"""
import argparse
import csv
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.feather as feather

DB = Path(__file__).resolve().parents[1]
FULL = DB / "cistarget"
FILTERED = DB / "cistarget_filtered"
PREFIX = "MSU7_TSS_up2000_down500"
RANK = FULL / f"{PREFIX}.genes_vs_motifs.rankings.feather"
SCORE = FULL / f"{PREFIX}.genes_vs_motifs.scores.feather"
REVERSE = FULL / f"{PREFIX}.motifs_vs_genes.scores.feather"
REDUCED = FILTERED / f"{PREFIX}.variable.genes_vs_motifs.rankings.feather"
TABLES = ("motif_annotations.tbl", "motif_annotations_experimental.tbl")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def files(folder, names):
    require(folder.is_dir() and not folder.is_symlink()
            and {p.name for p in folder.iterdir()} == set(names)
            and all(p.is_file() and not p.is_symlink() for p in folder.iterdir()),
            f"请检查目录及文件清单 {folder}")


def matrix(path, index, rows, columns, dtype):
    with path.open("rb") as f:
        require(f.read(6) == b"ARROW1", f"需要 Feather v2 文件 {path}")
    table = feather.read_table(path)
    require(table.column_names == columns + [index] and table[index].to_pylist() == rows,
            f"行列或编号顺序不符 {path}")
    numeric = table.drop([index])
    require(set(numeric.schema.types) == {pa.from_numpy_dtype(dtype)}, f"列类型异常 {path}")
    values = numeric.to_pandas().to_numpy()
    require(np.isfinite(values).all(), f"缺失或非有限数值 {path}")
    return values


def check_full(genes, motifs):
    files(FULL, [RANK.name, SCORE.name, REVERSE.name, "motif_scores.tsv"])
    ranks = matrix(RANK, "motifs", motifs, genes, np.int32)
    scores = matrix(SCORE, "motifs", motifs, genes, np.float32)
    reverse = matrix(REVERSE, "genes", genes, motifs, np.float32)
    require(np.array_equal(scores, reverse.T) and scores.min() >= 0, "分数为负或两个方向不互为转置。")
    del reverse

    # 按上游固定版本的随机顺序处理同分。只检查每个基因的实际名次，不调用建库程序。
    rng = np.random.default_rng(42)
    expected = np.arange(len(genes))
    excluded = []
    with (FULL / "motif_scores.tsv").open() as f:
        summary = csv.reader(f, delimiter="\t")
        require(next(summary, []) == ["motif_id", "positive_genes", "min_score", "max_score", "score_status"],
                "分数汇总表头不符。")
        for i, name in enumerate(motifs):
            row = scores[i]
            shuffle = rng.permutation(len(genes))
            order = shuffle[np.argsort(-row[shuffle], kind="quicksort")]
            require(np.array_equal(ranks[i, order], expected), f"缺失名次、排序方向或同分次序错误 {name}")
            low, high = row[order[-1]], row[order[0]]
            status = "constant" if low == high else "variable"
            if low == high:
                excluded.append([name, "all_zero" if high == 0 else "constant_nonzero"])
            require(next(summary, []) == [name, str(np.count_nonzero(row)), str(low), str(high), status],
                    f"分数汇总不符 {name}")
        require(next(summary, None) is None, "分数汇总有多余行。")
    require(len(excluded) < len(motifs), "所有矩阵均无分数差异，请检查输入。")
    return ranks, excluded


def check_subset(genes, motifs, ranks, excluded):
    files(FILTERED, [REDUCED.name, "excluded_motifs.tsv", *TABLES])
    with (FILTERED / "excluded_motifs.tsv").open() as f:
        require(list(csv.reader(f, delimiter="\t")) == [["motif_id", "reason"], *excluded],
                "排除清单与实际同分情况不符。")
    skip = {name for name, reason in excluded}
    keep = [name not in skip for name in motifs]
    selected = [name for name in motifs if name not in skip]
    reduced = matrix(REDUCED, "motifs", selected, genes, np.int32)
    require(selected and np.array_equal(reduced, ranks[keep]), "筛选库未完整保留原有排名。")
    return selected, reduced


def annotations(folder, motifs):
    # 按原表逐行筛选，防止漏掉同一 motif 对应的其他 TF，或改写证据类型。
    names = set(motifs)
    for filename, n in zip(TABLES, (9873, 55)):
        path = folder / filename
        with (DB / "motif_annotations" / filename).open() as f:
            header = f.readline()
            lines = f.readlines()
        require(len(lines) == n and header.startswith("#motif_id\tgene_name\t"), f"请复检第 22 步 {filename}")
        rows = [line for line in lines if line.split("\t", 1)[0] in names]
        require(path.read_text() == header + "".join(rows), f"配套注释与第 22 步不一致 {path}")
        pairs = [line.split("\t", 2)[:2] for line in rows]
        if filename == TABLES[0]:
            require({m for m, g in pairs} == names, "主表没有覆盖全部矩阵。")
        yield path, [(g, m) for m, g in pairs]


def test_reader(path, genes, motifs, ranks, tables):
    # 调用 pySCENIC 0.12.1 的 ctx 读库入口。只读，不运行调控网络分析。
    require(version("pyscenic") == "0.12.1", "请使用第 05 步的 pyscenic 环境。")
    from ctxcore.genesig import GeneSignature
    from pyscenic.cli.pyscenic import _load_dbs
    from pyscenic.utils import load_motif_annotations

    with path.open("rb") as f:
        db, = _load_dbs([f])
        data = db.load_full()
        require(list(data.index) == motifs and list(data.columns) == genes
                and np.array_equal(data.to_numpy(), ranks), f"pySCENIC 整表读回错误 {path}")
        tf = sorted({g for g, m in tables[0][1]})
        subset = db.load(GeneSignature(name="rice", gene2weight=tf))
        require(set(subset.columns) == set(tf) and subset.equals(data.loc[:, subset.columns]),
                f"pySCENIC 指定基因读回错误 {path}")
    for table, pairs in tables:
        require(load_motif_annotations(str(table)).index.tolist() == pairs, f"pySCENIC 注释读回错误 {table}")
    print(f"pySCENIC 0.12.1 已读回 {path.name} 及配套注释。")


def check(filtered, test):
    with (DB / "promoters/promoters.tsv").open() as f:
        genes = sorted(r["gene_id"] for r in csv.DictReader(f, delimiter="\t"))
    motifs = (DB / "clusterbuster/motifs.txt").read_text().splitlines()
    require(len(genes) == len(set(genes)) == 55986 and len(motifs) == 1331 and motifs == sorted(set(motifs)),
            "请先复检第 18、21 步。")
    ranks, excluded = check_full(genes, motifs)
    print(f"完整库 {len(motifs):,} × {len(genes):,}，全同分 {len(excluded)} 个 motif。")
    if filtered:
        motifs, ranks = check_subset(genes, motifs, ranks, excluded)
    tables = list(annotations(FILTERED if filtered else DB / "motif_annotations", motifs))
    if test:
        test_reader(REDUCED if filtered else RANK, genes, motifs, ranks, tables)
    label = "筛选库" if filtered else "完整库"
    print(f"PASS  23  {label} {len(motifs):,} 个 motif，{len(genes):,} 个基因，"
          f"主表 {len(tables[0][1]):,} 对，实验来源表 {len(tables[1][1])} 对。")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--filtered", action="store_true", help="同时核对筛选库和两张配套注释表")
    parser.add_argument("--test-pyscenic", action="store_true", help="在 pyscenic 环境用下游接口读回所选库")
    args = parser.parse_args()
    try:
        check(args.filtered, args.test_pyscenic)
    except ImportError as error:
        raise SystemExit(f"FAIL  23  请按说明选择 database 或 pyscenic 环境。{error}")
    except (OSError, ValueError, KeyError, csv.Error) as error:
        raise SystemExit(f"FAIL  23  {error}")
