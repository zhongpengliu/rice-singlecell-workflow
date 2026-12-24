#!/usr/bin/env python3

"""
汇总 pySCENIC ctx 得到的 regulon。

输入：02_ctx_regulons.tsv
输出：
  1. 04_regulon_summary.tsv          每个 regulon 的 TF 和靶基因数量
  2. 04_regulon_TF_target_pairs.tsv  每行一个 TF–target 关系
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config_utils import load_config, new_output_dir

from pyscenic.cli.utils import load_signatures


# Singularity 中的绝对路径。
# 新工作目录通过 --bind 挂载到容器内同名绝对路径。
cfg = load_config()
RESULTS = new_output_dir(cfg["outputs"]["summary"])
REGULON_FILE = Path(cfg["inputs"]["ctx_regulons"])
SUMMARY_FILE = RESULTS / "04_regulon_summary.tsv"
PAIR_FILE = RESULTS / "04_regulon_TF_target_pairs.tsv"

regulons = load_signatures(str(REGULON_FILE))

with SUMMARY_FILE.open("w") as summary, PAIR_FILE.open("w") as pairs:
    summary.write("regulon\tTF\tn_targets\ttarget_genes\n")
    pairs.write("regulon\tTF\ttarget_gene\n")

    for regulon in sorted(regulons, key=lambda x: x.transcription_factor):
        tf = regulon.transcription_factor
        genes = sorted(regulon.genes)

        summary.write(
            f"{regulon.name}\t{tf}\t{len(genes)}\t{','.join(genes)}\n"
        )

        for gene in genes:
            pairs.write(f"{regulon.name}\t{tf}\t{gene}\n")

print("regulon 数量：", len(regulons))
print("TF–target 关系数：", sum(len(x.genes) for x in regulons))
print("regulon 汇总：", SUMMARY_FILE)
print("TF–target 对：", PAIR_FILE)
