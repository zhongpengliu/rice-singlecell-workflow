#!/usr/bin/env python3
"""只读统计：269 个已注释 TF 在 GRN、ctx 和 regulon 中各剩多少。"""

from pathlib import Path

import pandas as pd
from pyscenic.cli.utils import load_signatures
from pyscenic.utils import load_motifs


# 运行容器时，/data 绑定 scenic/results_metacells，/cisdb 绑定 scenic/reference。
data = Path("/data")
reference = Path("/cisdb")

annotations = pd.read_csv(reference / "rice_plantTFDB_motif.tbl", sep="\t")
annotated_tfs = set(annotations["gene_name"])
print("注释表中的 motif：", annotations["#motif_id"].nunique())
print("注释表中的 TF：", len(annotated_tfs))

# 分块读取邻接表，避免把较大的 GRN 文件一次装入内存。
grn_tfs = set()
for chunk in pd.read_csv(
    data / "01-step1_adj.tsv", sep="\t", usecols=["TF"], chunksize=200000
):
    grn_tfs.update(chunk["TF"].dropna())
print("GRN 中的全部 TF：", len(grn_tfs))
print("GRN 中有 motif 注释的 TF：", len(grn_tfs & annotated_tfs))

ctx_file = data / "01-step2_reg.tsv"
motif_results = load_motifs(str(ctx_file), sep="\t")
print("ctx 富集结果行数：", len(motif_results))
print("ctx 涉及的 motif：", motif_results.index.get_level_values("MotifID").nunique())
print("ctx 涉及的 TF：", motif_results.index.get_level_values("TF").nunique())

regulons = load_signatures(str(ctx_file))
print("合并后的 regulon：", len(regulons))
print("其中目标基因不少于 10 个：", sum(len(r.genes) >= 10 for r in regulons))
print("regulon 涉及的不同 TF：", len({r.transcription_factor for r in regulons}))
print("regulon 的 score 全为 0：", all(r.score == 0 for r in regulons))
