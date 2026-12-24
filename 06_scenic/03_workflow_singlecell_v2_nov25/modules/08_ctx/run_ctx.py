# 与案例“2. cisTarget”对照：配置/输出校验在这里，唯一实际命令在run_ctx.sh。
import sys
import os
import subprocess
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config_utils import load_config, new_output_dir

cfg = load_config()

## inputs
f_loom_grn = cfg["inputs"]["metacell_loom"]
grn_output = cfg["inputs"]["grn_adjacencies"]

## outputs
out = new_output_dir(cfg["outputs"]["ctx"])
ctx_output = str(out / "02_ctx_regulons.tsv")

## reference
# 物种/参考替代：本工程要求RiceCombined单库通过05/05v来源合同，不照搬两个人类库。
f_db = cfg["inputs"]["rankings"]
f_motif_path = str(Path(cfg["inputs"]["combined_reference"]) / "motif_annotations.tbl")

#### 2. cisTarget
# 不自动接着执行07或09。所有科学参数仍取同一份配置，不新增示例默认值。
# shell中的pyscenic ctx是唯一执行命令；以下只是向其传入已解析值。
p = cfg["parameters"]["ctx"]
command = [
    "bash", str(Path(__file__).with_name("run_ctx.sh")),
    f_loom_grn, grn_output, ctx_output, f_motif_path, f_db,
    str(p["workers"]),
    str(p["rank_threshold"]),
    str(p["auc_threshold"]),
    str(p["nes_threshold"]),
    str(p["min_orthologous_identity"]),
    str(p["max_similarity_fdr"]),
    str(p["min_genes"]),
    " ".join(map(str, p["thresholds"])),
    " ".join(map(str, p["top_n_targets"])),
    " ".join(map(str, p["top_n_regulators"])),
    str(bool(p["mask_dropouts"])),
    str(bool(p["all_modules"])),
]
subprocess.run(command, check=True, env=dict(os.environ, SCENIC_CTX_CONFIGURED="1"))
# 子进程失败必须让作业失败；不能把空文件当成功。
if not (out / "02_ctx_regulons.tsv").stat().st_size:
    raise ValueError("ctx 输出为空")
print("完成后查看 ctx 结果：", out / "02_ctx_regulons.tsv")

from pyscenic.cli.utils import load_signatures

regs = load_signatures(str(out / "02_ctx_regulons.tsv"))
if not regs or len({r.name for r in regs}) != len(regs):
    raise ValueError("No/duplicate ctx regulons")
import json

(out / "QC.json").write_text(
    json.dumps(
        {
            "regulons": len(regs),
            "thresholds": p,
            "scope": "activating-only default; motif-supported candidates, not validated causal edges",
        }
    )
)
