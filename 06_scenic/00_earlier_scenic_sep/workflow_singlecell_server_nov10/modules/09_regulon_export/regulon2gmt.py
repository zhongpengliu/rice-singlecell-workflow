#!/usr/bin/env python3

"""把 pySCENIC ctx 结果转换为 GMT 和便于查看的 TXT。"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config_utils import load_config, new_output_dir

from pyscenic.cli.utils import load_signatures


# Singularity 中的绝对路径。
# 新工作目录通过 --bind 挂载到容器内同名绝对路径。
cfg = load_config()
results = new_output_dir(cfg["outputs"]["regulon_export"])
regulon_file = Path(cfg["inputs"]["ctx_regulons"])
project = results / "02_ctx"
min_regulon_size = cfg["parameters"]["export_min_targets"]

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
