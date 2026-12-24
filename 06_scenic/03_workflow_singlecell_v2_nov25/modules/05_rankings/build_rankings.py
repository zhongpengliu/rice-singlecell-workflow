import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config_utils import load_config, new_output_dir

import os
import subprocess

cfg = load_config()
out = new_output_dir(cfg["outputs"]["rankings"])
tools = Path(cfg["software"]["cistarget_tools"])
python = cfg["software"]["cistarget_python"]
fasta = Path(cfg["inputs"]["tss_fasta"])
reference = Path(cfg["inputs"]["combined_reference"])
prefix = out / cfg["parameters"]["rankings"]["db_prefix"]

# 输入：TSS FASTA + 合并后的 .cb + motif 列表。
# 仅为建库子进程指定工具环境；不依赖登录终端激活了哪个环境。
env = dict(os.environ)
env.pop(
    "PYTHONPATH", None
)  # cistarget must use its own environment, not host singlecell packages
env["PATH"] = str(Path(python).parent) + os.pathsep + env.get("PATH", "")
subprocess.run(
    [
        python,
        str(tools / "create_cistarget_motif_databases.py"),
        "-f",
        str(fasta),
        "-M",
        str(reference / "motifs_cb_format"),
        "-m",
        str(reference / "motifs_list.txt"),
        "-o",
        str(prefix),
        "-g",
        "^",
        "-t",
        str(cfg["parameters"]["rankings"]["threads"]),
        "-s",
        str(cfg["parameters"]["rankings"]["seed"]),
    ],
    env=env,
    check=True,
)

# 保留原建库的完整性检查：gene/motif 集合必须和输入一致。
# 此内部验证不是运行下一个分析模块。
verify = """
import sys
from pathlib import Path
sys.path.insert(0, sys.argv[4])
from cistarget_db import CisTargetDatabase
_, genes, motifs = CisTargetDatabase.get_all_region_or_gene_ids_and_motif_or_track_ids_from_db(sys.argv[1])
fasta_genes = {x[1:].split()[0] for x in Path(sys.argv[2]).read_text().splitlines() if x.startswith('>')}
expected_motifs = set(Path(sys.argv[3]).read_text().split())
if set(genes.ids) != fasta_genes or set(motifs.ids) != expected_motifs:
    raise ValueError('rankings 中的 gene/motif 与输入不一致')
print('rankings 验证通过；基因：', len(genes), 'motif：', len(motifs))
"""
rankings = str(prefix) + ".genes_vs_motifs.rankings.feather"
subprocess.run(
    [
        python,
        "-c",
        verify,
        rankings,
        str(fasta),
        str(reference / "motifs_list.txt"),
        str(tools),
    ],
    env=env,
    check=True,
)
print("完成后查看排名库：", rankings)
