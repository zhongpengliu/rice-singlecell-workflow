#!/usr/bin/env python3
"""只读复现 ctx 的建模块步骤，定位 TF 在建模块还是 motif 富集时丢失。"""

from pathlib import Path

import pandas as pd
from pyscenic.cli.utils import load_adjacencies, load_exp_matrix
from pyscenic.utils import load_motifs, modules_from_adjacencies


data = Path("/data")
input_data = Path("/input")
reference = Path("/cisdb")

annotations = pd.read_csv(reference / "rice_plantTFDB_motif.tbl", sep="\t")
annotated_tfs = set(annotations["gene_name"])

# 使用与默认 pyscenic ctx 相同的表达矩阵、邻接表和建模块参数。
adjacencies = load_adjacencies(str(data / "01-step1_adj.tsv"))
expression = load_exp_matrix(str(input_data / "00-2.mc_mat_for_step1.loom"))
modules = modules_from_adjacencies(adjacencies, expression)

grn_tfs = set(adjacencies["TF"]) & annotated_tfs
module_tfs = {m.transcription_factor for m in modules} & annotated_tfs
ctx_results = load_motifs(str(data / "01-step2_reg.tsv"), sep="\t")
ctx_tfs = set(ctx_results.index.get_level_values("TF")) & annotated_tfs

print("有 motif 注释、且进入 GRN 的 TF：", len(grn_tfs))
print("其中形成合格模块的 TF：", len(module_tfs))
print("其中通过 ctx 富集和注释的 TF：", len(ctx_tfs))
print("未形成合格模块的 TF：", len(grn_tfs - module_tfs))
print("形成模块但未通过 ctx 的 TF：", len(module_tfs - ctx_tfs))
