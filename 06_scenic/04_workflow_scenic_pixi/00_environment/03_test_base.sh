#!/usr/bin/env bash
# 用法：bash 00_environment/03_test_base.sh
# 只测试已安装的 base。使用内存中的两条模拟序列，不联网、不写分析结果。
set -euo pipefail
if (( $# > 0 )); then
    echo "用法：bash 00_environment/03_test_base.sh（无需参数）" >&2
    exit 2
fi
cd "$(dirname "$0")/.."

# 与前两步一致，优先使用个人目录中的 Pixi。
pixi="$HOME/.pixi/bin/pixi"
if [[ ! -e "$pixi" && ! -L "$pixi" ]]; then
    pixi=$(type -P pixi || true)
fi
if [[ ! -x "$pixi" ]]; then
    echo "找不到可执行的 Pixi，请先检查第一步的安装。" >&2
    exit 1
fi

if [[ ! -x .pixi/envs/base/bin/python ]]; then
    echo "未找到 base 中的 Python，请先检查 03_install_base.sh 的安装结果。" >&2
    exit 1
fi

# 禁止自动安装或更改锁文件。-I 隔离用户 Python 包，-B 不写字节码。
"$pixi" run --manifest-path pixi.toml --locked --no-install --offline -e base python -I -B - <<'PY'
from io import BytesIO
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd
import requests
import yaml
import pyBigWig

# 确认没有借用系统软件或其他项目的环境。
prefix = Path(".pixi/envs/base").resolve()
if Path(sys.prefix).resolve() != prefix:
    sys.exit(f"Python 不属于当前 base：{sys.executable}")
print("Python", sys.version.split()[0], sys.executable)
for module in (pd, np, yaml, requests, pyBigWig):
    if not Path(module.__file__).resolve().is_relative_to(prefix):
        sys.exit(f"{module.__name__} 来自其他环境：{module.__file__}")
    print(module.__name__, module.__version__)

# 45、47 和 52 步用同一个模块。轨道读写由第 52 步的独立示例测试。
if pyBigWig.__version__ != "0.3.24":
    sys.exit(f"pyBigWig 版本不符：{pyBigWig.__version__}")

for name in ("wget", "curl", "git", "pigz", "seqkit"):
    path = shutil.which(name)
    if not path or Path(path).parent.resolve() != prefix / "bin":
        sys.exit(f"{name} 缺失或来自其他环境：{path}")
    flag = "version" if name == "seqkit" else "--version"
    version = subprocess.check_output([path, flag], text=True, stderr=subprocess.STDOUT)
    print(version.splitlines()[0])

# pigz 压缩 FASTA → SeqKit 读取长度 → pandas、NumPy 和 YAML 核对结果。
fasta = b">example_a\nACGT\n>example_b\nACGTAACC\n"
compressed = subprocess.check_output(["pigz", "-p", "1", "-c"], input=fasta)
tsv = subprocess.check_output(["seqkit", "fx2tab", "-j", "1", "-n", "-l"], input=compressed)
table = pd.read_csv(BytesIO(tsv), sep="\t", names=["id", "length"])
expected = yaml.safe_load("example_a: 4\nexample_b: 8")
if table.id.tolist() != list(expected) or not np.array_equal(table.length, list(expected.values())):
    sys.exit(f"模拟序列检查失败：\n{table}")
print("PASS  base 环境测试通过，2 条序列共 12 bp。")
PY
