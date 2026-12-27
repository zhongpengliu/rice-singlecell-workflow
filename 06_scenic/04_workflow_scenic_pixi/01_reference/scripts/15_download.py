"""第 15 步只下载或导入一组 MSU7 原件。完成后查看 raw/组名/ 和末行 PASS。"""
import argparse
import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from check_msu7 import FILES, check
from reference_common import ARCHIVE_ERRORS, RAW, require

UGA = "https://rice.uga.edu/osa1r7_download"


def download(group, local):
    target = RAW / group
    require(not target.exists() and not target.is_symlink(),
            f"{target} 已存在，停止。请运行 check_msu7.py {group}。")
    if local is not None:
        for name in FILES[group]:
            require((local / name).is_file(), f"原件目录中缺少 {local / name}")

    # 保留官方文件名和 gzip 压缩。整组通过检查后才生成正式目录。
    RAW.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=RAW, prefix=f".{group}-") as tmp:
        stage = Path(tmp) / group
        stage.mkdir()
        for name in FILES[group]:
            if local is not None:
                print("本地导入", local / name, flush=True)
                shutil.copyfile(local / name, stage / name)
                continue
            print("下载", name, flush=True)
            progress = "--progress-bar" if sys.stderr.isatty() else "--silent"
            subprocess.run([
                "curl", "-q", "-fSL", progress, "--proto", "=https", "--connect-timeout", "25",
                "--speed-limit", "1", "--speed-time", "180", "--retry", "2", "--retry-all-errors",
                "-o", stage / name, f"{UGA}/{name}",
            ], check=True)

        check(group, stage)
        # 下载期间若其他任务已生成同名目录，保留对方的结果。
        subprocess.run(["mv", "-nT", stage, target], check=True)
        require(not stage.exists(), f"{target} 已存在，未覆盖。")
    print(f"PASS  {group}  本组原件已保存到 {target}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("group", choices=FILES)
    parser.add_argument("--from-dir", type=Path, help="从含本组压缩原件的目录导入，不联网")
    args = parser.parse_args()
    try:
        download(args.group, args.from_dir)
    except subprocess.CalledProcessError as error:
        raise SystemExit(f"FAIL  {args.group}  {error.cmd[0]} 退出码 {error.returncode}")
    except ARCHIVE_ERRORS as error:
        raise SystemExit(f"FAIL  {args.group}  {error}")
