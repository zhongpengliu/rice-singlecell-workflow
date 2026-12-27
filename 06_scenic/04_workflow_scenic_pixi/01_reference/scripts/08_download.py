"""每次只下载一组水稻原件。例：python 01_reference/scripts/08_download.py msu7
本地导入：在命令后加 --from-dir 原件目录。成功后查看 raw/组名/ 和末行 PASS。
"""
import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from check_reference import CHECKS, CIS_TABLE, CIS_ZIP, jaspar_records
from reference_common import ARCHIVE_ERRORS, RAW

# MSU7 全基因组和全部模型，保留 ChrUn、ChrSy 和转座元件相关注释。
SOURCES = {
    "msu7": [
        "https://rice.uga.edu/osa1r7_download/osa1_r7.asm.fa.gz",
        "https://rice.uga.edu/osa1r7_download/osa1_r7.all_models.gff3.gz",
    ],
    "rap_msu": [
        "https://rapdb.dna.naro.go.jp/download/archive/build5/RAP-MSU.txt.gz",
    ],
    "planttfdb": [
        "https://planttfdb.gao-lab.org/download/TF_list/Osj_TF_list.txt.gz",
        "https://planttfdb.gao-lab.org/download/motif/Osj_TF_binding_motifs.meme.gz",
        "https://planttfdb.gao-lab.org/download/motif/Osj_TF_binding_motifs_information.txt",
    ],
}


def cisbp_url():
    """按物种申请 TF 信息和 PWM。官网返回的临时地址不能重复写死。"""
    page = subprocess.check_output([
        "curl", "-q", "-fsSL", "--proto", "=https", "--connect-timeout", "25", "--max-time", "180",
        "--data-urlencode", "selSpec=Oryza_sativa",
        "--data-urlencode", "Spec[]=TF_Information",
        "--data-urlencode", "Spec[]=PWMs",
        "--data-urlencode", "submit=Download Species Archive!",
        "https://cisbp.ccbr.utoronto.ca/bulk_archive.php",
    ], text=True)
    link = re.search(r"tmp/Oryza_sativa_[A-Za-z0-9_:-]+\.zip", page)
    if not link:
        raise ValueError("CIS-BP 没有返回水稻 ZIP 地址，请检查官网或用 --from-dir。")
    return "https://cisbp.ccbr.utoronto.ca/" + link.group()


def get_file(url, output, local):
    if local is not None:
        print("本地原件", local / output.name, flush=True)
        shutil.copyfile(local / output.name, output)
        return

    print("下载", output.name, flush=True)
    # 不读个人 curl 配置。连接超时 25 秒，传输停滞 180 秒则报错，临时错误重试两次。
    progress = "--progress-bar" if sys.stderr.isatty() else "--silent"
    content_type = subprocess.check_output([
        "curl", "-q", "-fSL", progress, "--proto", "=https", "--connect-timeout", "25",
        "--speed-limit", "1", "--speed-time", "180", "--retry", "2",
        "-o", output, "-w", "%{content_type}", url,
    ], text=True)
    # RAP-DB 维护时会以 HTTP 200 返回网页。
    if "html" in content_type.lower():
        raise ValueError(f"{output.name} 收到网页，请稍后重试或用 --from-dir。")


def download(group, local):
    target = RAW / group
    if target.exists() or target.is_symlink():
        raise FileExistsError(f"{target} 已存在，停止。请用 check_reference.py 检查原件。")

    # 先在同一文件系统准备和验收，失败不留下正式目录。
    RAW.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=RAW, prefix=f".{group}-") as tmp:
        stage = Path(tmp) / group
        stage.mkdir()
        if group == "cisbp":
            url = cisbp_url() if local is None else None
            get_file(url, stage / CIS_ZIP, local)
            # 保留原 ZIP，只解出后续要读的 plus 表和原始矩阵。
            with ZipFile(stage / CIS_ZIP) as archive:
                archive.extract(CIS_TABLE, stage)
                for name in archive.namelist():
                    if re.fullmatch(r"pwms_all_motifs/M\d+_3\.10\.txt", name):
                        archive.extract(name, stage)
        elif group == "jaspar":
            # 按清单逐个取回 CORE 原始 JSON，保留 PFM、实验来源和蛋白编号。
            for row in jaspar_records():
                mid = row["matrix_id"]
                url = f"https://jaspar.elixir.no/api/v1/matrix/{mid}/"
                get_file(url, stage / f"{mid}.json", local)
        else:
            for url in SOURCES[group]:
                get_file(url, stage / Path(url).name, local)

        CHECKS[group](stage)
        # GNU mv -nT 可防止另一任务在下载期间创建的同名目录被覆盖。
        subprocess.run(["mv", "-nT", stage, target], check=True)
        if stage.exists():
            raise FileExistsError(f"{target} 已存在，未覆盖。")
    print(f"PASS  {group} 原件已保存到 {target}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("group", choices=CHECKS)
    parser.add_argument("--from-dir", type=Path, help="从本地目录读取原件，不联网")
    args = parser.parse_args()
    try:
        download(args.group, args.from_dir)
    except subprocess.CalledProcessError as error:
        raise SystemExit(f"FAIL  {args.group}  {error.cmd[0]} 退出码 {error.returncode}，请查看上方报错。")
    except ARCHIVE_ERRORS as error:
        raise SystemExit(f"FAIL  {args.group}  {error}")
