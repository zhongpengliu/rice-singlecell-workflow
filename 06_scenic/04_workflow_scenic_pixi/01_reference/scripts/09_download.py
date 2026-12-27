"""第 09 步每次取一类 GEO 原始附件。完成后查看 raw/GSE299004/ 下对应目录和末行 PASS。"""
import argparse
import subprocess
from pathlib import Path

from check_dap import SERIES, SUFFIX, samples
from geo_download import download
from reference_common import GEO_ERRORS


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kind", choices=SUFFIX)
    parser.add_argument("--from-dir", type=Path, help="只从指定目录导入同名原件")
    parser.add_argument("--resume", action="store_true", help="继续同类未完成的临时下载或导入")
    args = parser.parse_args()
    try:
        # 读取第 09 步的 56 个样本。两种附件分别保存，完成后停止。
        download(samples(), args.kind, SERIES / args.kind, args.from_dir, args.resume)
    except GEO_ERRORS + (subprocess.CalledProcessError,) as error:
        raise SystemExit(f"FAIL  {args.kind}  {error}")
