# 聚合层 AUCell：输入训练 metacell 与 ctx，输出 metacell 活性。
# 此层次不同于单细胞评分，不能混作独立生物重复。

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config_utils import load_config, new_output_dir

import subprocess

cfg = load_config()

out = new_output_dir(cfg["outputs"]["aucell"])
# 输入：loom + 完整 ctx TSV；GMT 的至少 10 个靶基因筛选不应用到这里。
command = [
    "pyscenic",
    "aucell",
    cfg["inputs"]["metacell_loom"],
    cfg["inputs"]["ctx_regulons"],
    "--num_workers",
    str(cfg["parameters"]["aucell"]["workers"]),
    "--seed",
    str(cfg["parameters"]["aucell"]["seed"]),
    "--auc_threshold",
    str(cfg["parameters"]["aucell"]["auc_fraction"]),
    "--output",
    str(out / "03_metacells_regulon_AUC.csv"),
]
subprocess.run(command, check=True)
print("完成后查看 metacell × regulon 活性：", out / "03_metacells_regulon_AUC.csv")
