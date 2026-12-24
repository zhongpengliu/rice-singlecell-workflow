import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config_utils import load_config, new_output_dir

import subprocess

cfg = load_config()

out = new_output_dir(cfg["outputs"]["ctx"])
# 输入：邻接表、loom、rankings 和 motif→TF 注释；采用原来的标准剪枝。
command = [
    cfg["software"]["singularity"], "exec", "--bind", cfg["container_bind"],
    cfg["software"]["pyscenic_image"], "pyscenic", "ctx",
    cfg["inputs"]["grn_adjacencies"],
    cfg["inputs"]["rankings"],
    "--annotations_fname", str(Path(cfg["inputs"]["combined_reference"]) / "motif_annotations.tbl"),
    "--expression_mtx_fname", cfg["inputs"]["metacell_loom"],
    "--mode", "dask_multiprocessing",
    "--num_workers", str(cfg["parameters"]["ctx"]["workers"]),
    "--output", str(out / "02_ctx_regulons.tsv"),
]
subprocess.run(command, check=True)
# 子进程失败必须让作业失败；不能把空文件当成功。
if not (out / "02_ctx_regulons.tsv").stat().st_size:
    raise ValueError("ctx 输出为空")
print("完成后查看 ctx 结果：", out / "02_ctx_regulons.tsv")
