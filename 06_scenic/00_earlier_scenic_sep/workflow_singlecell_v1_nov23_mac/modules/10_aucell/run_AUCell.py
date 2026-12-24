import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config_utils import load_config, new_output_dir

import subprocess

cfg = load_config()

out = new_output_dir(cfg["outputs"]["aucell"])
# 输入：loom + 完整 ctx TSV；GMT 的至少 10 个靶基因筛选不应用到这里。
command = [
    cfg["software"]["singularity"], "exec", "--bind", cfg["container_bind"],
    cfg["software"]["pyscenic_image"], "pyscenic", "aucell",
    cfg["inputs"]["metacell_loom"],
    cfg["inputs"]["ctx_regulons"],
    "--num_workers", str(cfg["parameters"]["aucell"]["workers"]),
    "--seed", str(cfg["parameters"]["aucell"]["seed"]),
    "--output", str(out / "03_metacells_regulon_AUC.csv"),
]
subprocess.run(command, check=True)
print("完成后查看 metacell × regulon 活性：", out / "03_metacells_regulon_AUC.csv")
