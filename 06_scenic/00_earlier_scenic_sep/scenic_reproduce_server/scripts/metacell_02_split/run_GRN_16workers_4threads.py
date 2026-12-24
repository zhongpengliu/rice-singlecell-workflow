#!/usr/bin/env python3

"""为 GRNBoost2 创建 16 个 worker，每个 worker 使用 4 个任务线程。"""

from distributed import LocalCluster
from pyscenic.cli.pyscenic import main

ROOT = "/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce"

# 输入：metacell counts 矩阵，以及表达矩阵中有 motif 支持的候选 TF。
LOOM = f"{ROOT}/input_metacells/00-2.mc_mat_for_step1.loom"
TFS = f"{ROOT}/input_metacells/Rice_motif_supported_TFs.txt"

# 输出：三列 TF、target、importance；供下一步 ctx 使用。
OUTPUT = f"{ROOT}/results_metacells/01_GRNBoost2_adjacencies.tsv"

if __name__ == "__main__":
    # 16 个进程 × 每个进程 4 个任务线程，共 64 个任务执行线程。
    # 同一个 worker 的 4 个线程共享 30GB 内存预算。
    # 30GB 是十进制，约 28GiB；这是预算，不是启动时预占的内存。
    with LocalCluster(
        n_workers=16,
        threads_per_worker=4,
        processes=True,
        memory_limit="30GB",
        dashboard_address=None,
    ) as cluster:
        print("GRN 配置：16 个 worker × 4 个线程；每个 worker 30GB", flush=True)

        # main(["grn", ...]) 就是从 Python 调用 pyscenic grn。
        # --client_or_address 让 GRN 使用上面创建的集群。
        main([
            "grn", LOOM, TFS,
            "--method", "grnboost2",
            "--seed", "1",
            "--client_or_address", cluster.scheduler_address,
            "--output", OUTPUT,
        ])
