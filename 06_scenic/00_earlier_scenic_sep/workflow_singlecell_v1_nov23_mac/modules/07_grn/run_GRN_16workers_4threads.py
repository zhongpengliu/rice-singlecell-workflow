import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config_utils import load_config, new_output_dir

from distributed import LocalCluster
from pyscenic.cli.pyscenic import main

# 输入：metacell counts loom + 有 motif 支持的 TF 列表。
# 输出：TF、target、importance 邻接表；完成后查看行数和 TF/target 名称。
# 必须有 main 保护：worker 子进程导入脚本时，不能重新创建输出目录/集群。
if __name__ == "__main__":
    cfg = load_config()
    out = new_output_dir(cfg["outputs"]["grn"])
    params = cfg["parameters"]["grn"]
    with LocalCluster(
        n_workers=params["workers"],
        threads_per_worker=params["threads_per_worker"],
        processes=True,
        memory_limit=params["memory_per_worker"],
        dashboard_address=None,
    ) as cluster:
        print("GRN 配置：", params, flush=True)
        main([
            "grn", cfg["inputs"]["metacell_loom"],
            cfg["inputs"]["grn_tf_list"],
            "--method", "grnboost2", "--seed", str(params["seed"]),
            "--client_or_address", cluster.scheduler_address,
            "--output", str(out / "01_GRNBoost2_adjacencies.tsv"),
        ])
    # 保留旧 Slurm 中的非空输出检查；失败不能被当作完成。
    adjacency = out / "01_GRNBoost2_adjacencies.tsv"
    if not adjacency.is_file() or not adjacency.stat().st_size:
        raise ValueError("GRNBoost2 没有生成非空邻接表")
    print("GRN 完成：", adjacency)
