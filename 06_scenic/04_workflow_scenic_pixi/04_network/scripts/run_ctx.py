"""用 MSU7 正式筛选库运行一次 ctx。输入为候选网络、表达矩阵、注释范围和一个新目录。"""
import argparse
import csv
import os
import shutil
import subprocess
import sys
from importlib.metadata import distribution, version
from pathlib import Path
from tempfile import TemporaryDirectory

LIB = Path(__file__).resolve().parents[2] / "02_database/cistarget_filtered"
RANKS = LIB / "MSU7_TSS_up2000_down500.variable.genes_vs_motifs.rankings.feather"
TABLES = {"main": "motif_annotations.tbl", "experimental": "motif_annotations_experimental.tbl"}


def aligned_copy(folder):
    """只改临时包。注释去重后，先恢复 TF–motif 行序，再用布尔位置选择曲线和排名。"""
    dist = distribution("pyscenic")
    if dist.version != "0.12.1" or version("ctxcore") != "0.2.0":
        raise ValueError("仅支持锁定的 pySCENIC 0.12.1 和 ctxcore 0.2.0。")
    package = folder / "pyscenic"
    shutil.copytree(dist.locate_file("pyscenic"), package,
                    ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    source = package / "transform.py"
    code = source.read_text()
    anchor = '        ~annotated_features.index.duplicated(keep="last")\n    ]\n'
    restore = "    annotated_features = annotated_features.loc[enriched_features.index]\n"
    if (code.count(anchor) != 1 or restore in code
            or anchor + "    annotated_features_idx = (" not in code):
        raise ValueError("原版注释去重位置异常或已修正，停止。请检查 Pixi 环境。")
    source.write_text(code.replace(anchor, anchor + restore))
    return source


def run(args):
    out = args.outdir
    if out.exists() or out.is_symlink():
        raise FileExistsError(f"{out} 已存在，请单独复检或指定新目录。")
    if args.workers < 1:
        raise ValueError("--workers 至少为 1。")
    table = LIB / TABLES[args.table]
    for path in (args.edges, args.expression, RANKS, table):
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(f"文件缺失或为空 {path}")
    if args.edges.suffix not in (".csv", ".tsv") or args.expression.suffix not in (".csv", ".tsv", ".loom"):
        raise ValueError("网络用 TSV 或 CSV。表达用 CSV、TSV 或 Loom，不能直接读 RDS。")
    with args.edges.open() as f:
        sep = "\t" if args.edges.suffix == ".tsv" else ","
        if next(csv.reader(f, delimiter=sep)) != ["TF", "target", "importance"]:
            raise ValueError("请提供含 TF、target、importance 三列的候选网络。")

    # CSV 读入时可能自动给重复列加 .1，先检查文件里的基因名。
    if args.expression.suffix == ".loom":
        import h5py
        with h5py.File(args.expression, "r") as loom:
            if "row_attrs/Gene" not in loom or "col_attrs/CellID" not in loom:
                raise ValueError("Loom 缺少 Gene 或 CellID。")
            genes = loom["row_attrs/Gene"][:].ravel().tolist()
    else:
        with args.expression.open() as f:
            sep = "\t" if args.expression.suffix == ".tsv" else ","
            genes = next(csv.reader(f, delimiter=sep), [])[1:]
    if not genes or len(genes) != len(set(genes)) or not all(g.strip() for g in genes):
        raise ValueError("表达矩阵的基因名为空或重复。请核对原始输入。")

    # 本次进程和本地 Dask 子进程使用同一临时包。只在确认实际导入位置后调用官方 CLI。
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent, prefix=".ctx-") as tmp:
        work = Path(tmp).resolve()
        patched = aligned_copy(work)
        sys.path.insert(0, str(work))
        os.environ["PYTHONPATH"] = str(work)
        for name in ("OMP", "OPENBLAS", "MKL", "NUMBA", "NUMEXPR"):
            os.environ[name + "_NUM_THREADS"] = "1"
        from pyscenic.cli.pyscenic import main
        from pyscenic.prune import module2features_auc1st_impl

        if Path(module2features_auc1st_impl.__code__.co_filename).resolve() != patched:
            raise RuntimeError("加载的 ctx 未使用本次修正副本，停止。")
        result = work / "result"
        result.mkdir()
        output = result / f"ctx_{args.table}.tsv"
        print(f"pySCENIC 0.12.1 行序修正已加载。{table.name}，{args.workers} 个 worker。", flush=True)
        # 第 24 步的正式库参数。一次只跑一张注释表。CLI 出错会直接终止。
        main(["ctx", str(args.edges), str(RANKS),
              "--annotations_fname", str(table), "--expression_mtx_fname", str(args.expression),
              "--mode", "dask_multiprocessing", "--num_workers", str(args.workers),
              "--rank_threshold", "5000", "--auc_threshold", "0.05", "--nes_threshold", "3.0",
              "--min_genes", "20", "--output", str(output)])

        # 写完才整体移入新目录。GNU mv -nT 跳过已存在的目标时也可能返回 0。
        with output.open() as f:
            header = [f.readline() for _ in range(3)]
            if "TargetGenes\tRankAtMax" not in header[1] or not f.readline().strip():
                raise ValueError("ctx 没有可用的富集行。请核对输入、编号和注释范围。")
        subprocess.run(["mv", "-nT", "--", result, out], check=True)
        if result.exists():
            raise FileExistsError(f"{out} 已存在，未覆盖。")
    print(f"已生成 {out / output.name}。请使用相同的四个位置参数单独运行 check_ctx.py。")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("edges", type=Path, help="GRN 候选网络 TSV 或 CSV")
    parser.add_argument("expression", type=Path, help="细胞 × 基因的 CSV / TSV 或基因 × 细胞的 Loom")
    parser.add_argument("table", choices=TABLES, help="main 主表，experimental 实验来源表")
    parser.add_argument("outdir", type=Path, help="全新的输出目录")
    parser.add_argument("--workers", type=int, default=1, help="本地 worker 数，默认 1")
    run(parser.parse_args())
