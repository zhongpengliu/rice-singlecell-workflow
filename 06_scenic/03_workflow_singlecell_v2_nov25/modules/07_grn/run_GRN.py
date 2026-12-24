# 07配置适配与原输出校验；真正的案例命令在同目录run_GRN.sh。
# 正式入口仍是workflow.py的07单步事务，不在此提交作业或串联08。
import os
import sys
import subprocess
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config_utils import load_config, new_output_dir


if __name__ == "__main__":
    cfg = load_config()

    ## inputs
    f_loom_grn = cfg["inputs"]["metacell_loom"]

    ## outputs
    out = new_output_dir(cfg["outputs"]["grn"])
    grn_output = str(out / "01_GRNBoost2_adjacencies.tsv")

    ## reference
    f_tfs = cfg["inputs"]["grn_tf_list"]

    #### 1. build GRN
    # 已真正切换为multiprocessing；无LocalCluster/Dask心跳/每worker内存预算。
    params = cfg["parameters"]["grn"]
    subprocess.run(
        [
            "bash", str(Path(__file__).with_name("run_GRN.sh")),
            f_loom_grn, f_tfs, grn_output,
            str(params["workers"]), str(params["seed"]),
        ],
        check=True,
        env=dict(os.environ, SCENIC_GRN_CONFIGURED="1"),
    )

    ## 查看结果：原非空/数值/非self-loop校验保持不变。
    # 保留旧 Slurm 中的非空输出检查；失败不能被当作完成。
    adjacency = out / "01_GRNBoost2_adjacencies.tsv"
    if not adjacency.is_file() or not adjacency.stat().st_size:
        raise ValueError("GRNBoost2 没有生成非空邻接表")
    print("GRN 完成：", adjacency)

    import pandas as pd, numpy as np, json

    n = 0
    targets = set()
    tfs = set()
    for chunk in pd.read_csv(adjacency, sep="\t", chunksize=1000000):
        if (
            not np.isfinite(chunk.importance).all()
            or (chunk.importance < 0).any()
            or chunk.TF.eq(chunk.target).any()
        ):
            raise ValueError("Invalid adjacency")
        n += len(chunk)
        targets.update(chunk.target)
        tfs.update(chunk.TF)
    if not n:
        raise ValueError("No edges")
    (out / "QC.json").write_text(
        json.dumps({"edges": n, "TFs": len(tfs), "targets": len(targets)})
    )
