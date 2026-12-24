#!/usr/bin/env python3
"""将水稻 metacell 的 pySCENIC ctx 结果导出为 GMT 和 TXT。"""

import sys
from pyscenic.cli.utils import load_signatures

# /data 对应 HPC 的 scenic/results_metacells/（运行容器时绑定）。
regulon_file = "/data/01-step2_reg.tsv"
project = "/data/02-rice_metacells"
min_regulon_size = 10


def get_motif_id(regulon):
    # 自建的水稻 motif 不使用案例中的人类 motif 图片网址。
    for elem in regulon.context:
        if elem.endswith(".png"):
            return elem[:-4]
    return ""


print("""
##############################################
1. Transform regulons to gmt file ...
##############################################
""")
sys.stdout.flush()

regulons = load_signatures(regulon_file)
select_cols = [i.name for i in regulons if len(i.genes) >= min_regulon_size]
gmt_file = project + ".regulons.gmt"
txt_file = project + ".regulons.txt"

fo1 = open(gmt_file, "w")
fo2 = open(txt_file, "w")
for i in regulons:
    if i.name in select_cols:
        motif = get_motif_id(i)
        genes = "\t".join(i.genes)
        # i.name 保留可能存在的 (+)/(-) 标记，避免不同 regulon 同名。
        tf = "%s(%sg)" % (i.name, len(i.genes))
        fo1.write("%s\t%s\t%s\n" % (tf, motif, genes))
        fo2.write("%s\t%s\t%s\n" % (tf, motif, genes.replace("\t", ",")))

fo1.close()
fo2.close()
