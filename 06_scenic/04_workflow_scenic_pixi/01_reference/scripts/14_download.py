"""第 14 步下载或导入冷响应 DAP-seq 原表。完成后查看 raw/rice_cold_regulome/this_study/。"""
import argparse
import gzip
import shutil
import subprocess
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory

from check_cold import ORIGINAL, SERIES, check, peaks, read_table
from reference_common import GEO_ERRORS, RAW, require

URL = f"https://plantencode.fun/regulome/rice/data/rice_cold_regulome/{ORIGINAL}"


def download(local):
    require(not SERIES.exists() and not SERIES.is_symlink(),
            f"{SERIES} 已存在，停止。请运行 check_cold.py。")
    counts, selected = read_table()
    if local is not None:
        require((local / ORIGINAL).is_file(), f"请指定包含 {ORIGINAL} 的原件目录。")

    # 保留作者的 23 个 TF 合并原件。整组复检通过后再生成正式目录。
    RAW.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=RAW, prefix=".rice_cold_regulome-") as tmp:
        folder = Path(tmp) / "rice_cold_regulome"
        original = folder / "original" / ORIGINAL
        original.parent.mkdir(parents=True)
        if local is None:
            print("下载", URL, flush=True)
            subprocess.run([
                "curl", "-q", "-fsSL", "--proto", "=https", "--connect-timeout", "25",
                "--speed-limit", "1", "--speed-time", "180", "--retry", "2", "--retry-all-errors",
                "-o", original, URL,
            ], check=True)
        else:
            print("本地导入", local / ORIGINAL, flush=True)
            shutil.copyfile(local / ORIGINAL, original)

        # 按原表第 6 列分流，一次读取，保留原行。只为表 1 的 20 个新测 TF 打开输出文件。
        subset = folder / "this_study"
        subset.mkdir()
        with ExitStack() as stack:
            files = {}
            for tf, name in selected.items():
                files[tf] = stack.enter_context(gzip.GzipFile(subset / name, "xb", mtime=0))
            for tf, line in peaks(original, counts):
                if tf in files:
                    files[tf].write(line)

        check(folder, counts, selected)
        subprocess.run(["mv", "-nT", folder, SERIES], check=True)
        require(not folder.exists(), f"{SERIES} 已存在，未覆盖。")
    print(f"PASS  rice_cold_regulome  原件和 20 份峰表已保存到 {SERIES}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--from-dir", type=Path, help="从含作者原始 .bed.gz 的目录导入，不联网")
    args = parser.parse_args()
    try:
        download(args.from_dir)
    except subprocess.CalledProcessError as error:
        raise SystemExit(f"FAIL  rice_cold_regulome  {error.cmd[0]} 退出码 {error.returncode}")
    except GEO_ERRORS as error:
        raise SystemExit(f"FAIL  rice_cold_regulome  {error}")
