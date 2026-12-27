"""第 31 步。用全部表达基因、筛过的调控因子和固定种子 42 运行一次 GRNBoost2。"""
import argparse
import os
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

# 每个 worker 的并发由 Dask 管理，避免数值库再占用整台机器。
for lib in ("OMP", "OPENBLAS", "MKL", "NUMEXPR", "NUMBA"):
    os.environ[lib + "_NUM_THREADS"] = "1"


def run(args):
    if args.out.exists() or args.out.is_symlink():
        raise FileExistsError(f"{args.out} 已存在，请复检或换新目录。")
    if min(args.workers, args.threads) < 1:
        raise ValueError("worker 数和线程数必须为正。")
    import h5py
    from distributed import LocalCluster
    from pyscenic.cli.pyscenic import main

    tfs = args.tfs.read_text().splitlines()
    with h5py.File(args.loom, "r") as h:
        genes = h["row_attrs/Gene"].asstr()[:].tolist()
        cells = h["col_attrs/CellID"].asstr()[:].tolist()
        if h["matrix"].shape != (len(genes), len(cells)) or len(cells) != len(set(cells)):
            raise ValueError("Loom 行列或 CellID 异常。")
    if (len(genes) != len(set(genes)) or len(tfs) != len(set(tfs)) or len(tfs) < 2
            or not set(tfs) <= set(genes) or not all(x.strip() for x in tfs)):
        raise ValueError("请复检 Loom 的 Gene 和第 30 步的 TF 名单。")

    print(f"GRNBoost2 seed 42，{len(tfs)} 个 TF，{len(genes)} 个靶基因候选，{len(cells)} 列。", flush=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.out.parent) as tmp:
        result = Path(tmp) / "result"
        result.mkdir()
        edges = result / "adjacencies.tsv"
        # 只在本节点计算。最终全表合并时单个 worker 需要足够内存。
        with LocalCluster(host="127.0.0.1", n_workers=args.workers, threads_per_worker=args.threads,
                          processes=True, memory_limit=args.memory, dashboard_address=None) as cluster:
            main(["grn", str(args.loom), str(args.tfs), "--method", "grnboost2", "--seed", "42",
                  "--client_or_address", cluster.scheduler_address, "--output", str(edges)])
        with edges.open() as f:
            if f.readline().strip() != "TF\ttarget\timportance" or not f.readline().strip():
                raise ValueError("未得到有效的候选边表。")
        subprocess.run(["mv", "-nT", "--", result, args.out], check=True)
        if result.exists():
            raise FileExistsError("结果目录已存在，未覆盖。")
    print(f"请单独复检 {args.out / edges.name}，确认全部靶基因均完成回归。")


# Dask 子进程导入脚本时不能再次启动集群。
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("loom", type=Path)
    parser.add_argument("tfs", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--workers", type=int, required=True)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--memory", required=True, help="单个 worker 上限，例如 36GiB")
    run(parser.parse_args())
