"""第 10 步只取 GSE299004 的同板阴性对照。完成后查看 raw/GSE299004/controls/ 中的 20 个 .bw 文件。"""
import argparse
import subprocess
from pathlib import Path

from check_controls import CONTROLS, controls
from geo_download import download
from reference_common import GEO_ERRORS


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--from-dir", type=Path, help="从指定目录复制 GEO 原名的 20 份对照 bigWig")
    parser.add_argument("--resume", action="store_true", help="继续未完成的对照下载或导入")
    args = parser.parse_args()
    try:
        # 先核对两张清单。每个对照只下载一次，原有样本目录保持不动。
        download(controls(), "bigWig", CONTROLS, args.from_dir, args.resume)
    except GEO_ERRORS + (subprocess.CalledProcessError,) as error:
        raise SystemExit(f"FAIL  controls  {error}")
