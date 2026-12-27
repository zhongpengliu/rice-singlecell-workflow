"""第 13 步只下载或导入 GSE207402 的四份峰表。完成后查看 experiments/ 和 controls/。"""
import argparse
import shutil
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

from check_gse207402 import FOLDERS, SERIES, check, samples
from reference_common import GEO_ERRORS, require

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6285nnn"


def download(local):
    require(not SERIES.exists() and not SERIES.is_symlink(), f"{SERIES} 已存在，停止。请运行 check_gse207402.py。")
    if local is not None:
        require(local.is_dir(), f"本地原件目录不存在 {local}")
    rows = samples()
    SERIES.parent.mkdir(exist_ok=True)
    # 同一组数据全部检查通过才发布。下载失败时不留下不完整的正式目录。
    with TemporaryDirectory(dir=SERIES.parent, prefix=".GSE207402-") as tmp:
        folder = Path(tmp) / "GSE207402"
        folder.mkdir()
        for subdir in FOLDERS.values():
            (folder / subdir).mkdir()
        for row in rows:
            name = row["peak_file"]
            subdir = FOLDERS[row["role"]]
            dest = folder / subdir / name
            if local is not None:
                # 支持 GEO 解包后的平铺目录，或本步骤已分组的原件目录。
                source = local / name if (local / name).is_file() else local / subdir / name
                print("本地导入", source, flush=True)
                shutil.copyfile(source, dest)
            else:
                url = f"{GEO}/{row['gsm']}/suppl/{name}"
                print("下载", name, flush=True)
                subprocess.run([
                    "curl", "-q", "-fsSL", "--proto", "=https", "--connect-timeout", "25",
                    "--max-time", "180", "--retry", "2", "--retry-all-errors", "-o", dest, url,
                ], check=True)
        check(folder, rows)
        subprocess.run(["mv", "-nT", folder, SERIES], check=True)
        require(not folder.exists(), f"{SERIES} 已存在，未覆盖。")
    print(f"PASS  GSE207402  4 份原件已保存到 {SERIES}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--from-dir", type=Path, help="从指定目录导入 4 份原始 narrowPeak.gz，不联网")
    args = parser.parse_args()
    try:
        download(args.from_dir)
    except subprocess.CalledProcessError as error:
        raise SystemExit(f"FAIL  GSE207402  {error.cmd[0]} 退出码 {error.returncode}")
    except GEO_ERRORS as error:
        raise SystemExit(f"FAIL  GSE207402  {error}")
