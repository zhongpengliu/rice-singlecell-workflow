#!/usr/bin/env python3

"""把 pySCENIC ctx 结果转换为 GMT 和便于查看的 TXT。"""

from pathlib import Path
from pyscenic.cli.utils import load_signatures


# Singularity 中的绝对路径。
# 新工作目录通过 --bind 挂载到容器内同名绝对路径。
results = Path("/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce/results_metacells")
regulon_file = results / "02_ctx_regulons.tsv"
project = results / "02_ctx"
min_regulon_size = 10       # 至少保留 10 个靶基因

regulons = load_signatures(str(regulon_file))
regulons = [x for x in regulons if len(x.genes) >= min_regulon_size]

gmt_file = Path(str(project) + ".regulons.gmt")
txt_file = Path(str(project) + ".regulons.txt")
description = "Rice_CISBP310_PlantTFDBv5"

with gmt_file.open("w") as gmt, txt_file.open("w") as txt:
    for regulon in regulons:
        genes = list(regulon.genes)
        name = f"{regulon.transcription_factor}({len(genes)}g)"

        gmt.write("\t".join([name, description, *genes]) + "\n")
        txt.write(f"{name}\t{description}\t{','.join(genes)}\n")

print("保留的 regulon：", len(regulons))
print("GMT：", gmt_file)
print("TXT：", txt_file)
