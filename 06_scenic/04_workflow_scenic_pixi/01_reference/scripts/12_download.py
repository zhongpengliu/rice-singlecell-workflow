"""第 12 步下载日本晴 OsWRKY11 的两份峰表及来源记录。查看 raw/GSE266156/ 和末行 PASS。"""
import argparse
import shutil
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

from check_wrky11 import RUNS, SERIES, SOFT, check, samples
from reference_common import GEO_ERRORS, require

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE266nnn/GSE266156"
ENA = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1106022&result=read_run"
       "&fields=run_accession,experiment_accession,sample_accession,secondary_sample_accession,"
       "study_accession,secondary_study_accession,scientific_name,experiment_title,library_layout,"
       "library_strategy,read_count,base_count,fastq_bytes,fastq_ftp&format=tsv")


def download(local):
    require(not SERIES.exists() and not SERIES.is_symlink(), f"{SERIES} 已存在，停止。请运行 check_wrky11.py。")
    if local is not None:
        require(local.is_dir(), f"本地原件目录不存在 {local}")
    rows = samples()
    # 峰表是系列附件。两个实验都使用 DZZ，对照本身没有单独的峰表。
    files = {SOFT: f"{GEO}/soft/{SOFT}", RUNS: ENA}
    for row in rows:
        if row["role"] == "experiment":
            name = row["peak_file"]
            files[name] = f"{GEO}/suppl/{name}"

    # 每份文件很小。先在同一文件系统内检查，全部通过才生成正式目录。
    SERIES.parent.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=SERIES.parent, prefix=".GSE266156-") as tmp:
        folder = Path(tmp) / "GSE266156"
        folder.mkdir()
        for name, url in files.items():
            if local is not None:
                print("本地导入", local / name, flush=True)
                shutil.copyfile(local / name, folder / name)
            else:
                print("下载", name, flush=True)
                subprocess.run([
                    "curl", "-q", "-fsSL", "--proto", "=https", "--connect-timeout", "25",
                    "--max-time", "180", "--retry", "2", "--retry-all-errors",
                    "-o", folder / name, url,
                ], check=True)
        check(folder, rows)
        subprocess.run(["mv", "-nT", folder, SERIES], check=True)
        require(not folder.exists(), f"{SERIES} 已存在，未覆盖。")
    print(f"PASS  GSE266156  4 份原件已保存到 {SERIES}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--from-dir", type=Path, help="从同一目录导入 4 份原件，不联网")
    args = parser.parse_args()
    try:
        download(args.from_dir)
    except subprocess.CalledProcessError as error:
        raise SystemExit(f"FAIL  GSE266156  {error.cmd[0]} 退出码 {error.returncode}")
    except GEO_ERRORS as error:
        raise SystemExit(f"FAIL  GSE266156  {error}")
