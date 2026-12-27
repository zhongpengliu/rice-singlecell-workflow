"""第 09、10 步共用的 GEO 下载与本地导入。由各步脚本指定清单、文件类型和输出目录。"""
import shutil
import subprocess
import time

from check_dap import check_file, filename
from reference_common import require


def fetch(row, kind, path):
    # 从 GSM 样本目录直接取得单个附件，无需下载整个系列的 TAR。
    gsm = row["gsm"]
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm[:-3]}nnn/{gsm}/suppl/{path.name}"
    expected = int(row[kind + "_bytes"])
    size = path.stat().st_size if path.exists() else 0
    stalls = 0
    while size < expected:
        # 每次重新调用 curl -C -，按当前文件长度续传，保留上次中断前已收到的字节。
        result = subprocess.run([
            "curl", "-q", "-fsSL", "--proto", "=https", "--connect-timeout", "25",
            "--speed-limit", "65536", "--speed-time", "45",
            "-C", "-", "-o", path, url,
        ])
        if result.returncode == 0:
            break
        # 临时连接或传输错误，在没有收到新字节时只重试两次。其他错误立即停止。
        current = path.stat().st_size if path.exists() else 0
        stalls = stalls + 1 if current == size else 0
        if result.returncode not in (5, 6, 7, 18, 28, 35, 52, 55, 56, 92) or stalls > 2:
            raise OSError(f"{gsm}  curl 退出码 {result.returncode}，排查后可用 --resume。")
        print(f"{gsm}  准备续传 {current:,}/{expected:,} 字节", flush=True)
        size = current
        time.sleep(3)


def download(rows, kind, target, local, resume):
    work = target.parent / f".{target.name}.incomplete"
    require(not target.exists() and not target.is_symlink(), f"{target} 已存在，停止。请运行对应的只读检查。")
    if local is not None:
        require(local.is_dir(), f"本地原件目录不存在 {local}")
    target.parent.mkdir(parents=True, exist_ok=True)
    if resume:
        require(work.is_dir() and not work.is_symlink(), f"没有可继续的临时目录 {work}")
    else:
        require(not work.exists() and not work.is_symlink(), f"{work} 已存在。继续未完成的任务请加 --resume。")
        work.mkdir()

    # 临时目录只保存原件。已有完整文件会复检，正式结果不覆盖。
    expected = {filename(r, kind) for r in rows}
    require({p.name for p in work.iterdir()} <= expected, f"{work} 内有清单外文件，请先核对。")
    for i, row in enumerate(rows, 1):
        path = work / filename(row, kind)
        require(not path.is_symlink(), f"临时文件不能是链接 {path}")
        label = row.get("tf_transcript_id", row["plate_id"])
        print(f"[{i:02d}/{len(rows)}]  {row['gsm']}  {label}  {kind}", flush=True)
        if path.is_file() and path.stat().st_size == int(row[kind + "_bytes"]):
            check_file(path, row, kind)
            continue
        if local is None:
            fetch(row, kind, path)
        else:
            # 从本地原件导入时全程不联网，恢复时从已复制的长度继续。
            source = local / path.name
            require(source.stat().st_size == int(row[kind + "_bytes"]), f"{source} 大小不符。")
            with source.open("rb") as src, path.open("ab") as dst:
                src.seek(dst.tell())
                shutil.copyfileobj(src, dst)
        check_file(path, row, kind)

    # 本组全部通过后才发布。GNU mv -nT 防止下载期间出现同名目录。
    subprocess.run(["mv", "-nT", work, target], check=True)
    require(not work.exists(), f"{target} 已存在，未覆盖。")
    print(f"PASS  {target.name}  {len(rows)} 份原件已保存到 {target}")
