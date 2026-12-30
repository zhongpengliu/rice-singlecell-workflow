"""第 66 步。同原目录或另一份 V2 结果逐文件比较，只读两侧。
示例  compare_results.py rice --legacy .   或   compare_results.py rice --other /path/to/project repeat66
"""
import argparse
import gzip
from pathlib import Path
import subprocess
import sys
from layout66 import directory, expected, valid

parser = argparse.ArgumentParser(description="按相同口径比较两份完整的 09 结果")
parser.add_argument("run", help="当前项目 V2 运行名")
mode = parser.add_mutually_exclusive_group(required=True)
mode.add_argument("--legacy", metavar="ROOT", help="旧 09 所在项目根目录，固定读原版 rice")
mode.add_argument("--other", nargs=2, metavar=("ROOT","RUN"), help="另一份 V2 的项目根目录与运行名")
options = parser.parse_args()
legacy = options.legacy is not None
other, label = (options.legacy,"rice") if legacy else options.other
left_run, right_run = valid(options.run), valid(label)


def equal_bytes(a, b):
    read = gzip.open if a.name.endswith(".gz") else open
    with read(a,"rb") as f, read(b,"rb") as g:
        while True:
            piece = f.read(1024*1024)
            if piece != g.read(1024*1024):
                return False
            if not piece:
                return True


def pdf_output(path, tool):
    if tool == "text":
        return subprocess.check_output(["/usr/bin/pdftotext","-raw",path,"-"])
    return subprocess.check_output(["/usr/bin/pdftoppm","-scale-to","1024",path])


# PDF 的内部编号和创建时间可能不同。逐份比较提取的文字与同尺度渲染像素。
tables = graphics = documents = pages = 0
for step,area,name in expected():
    a = directory(Path.cwd(),step,area,left_run)/name
    b = directory(Path(other).resolve(),step,area,right_run,legacy)/name
    for path in (a,b):
        if not path.is_file() or not path.stat().st_size or path.resolve()!=path:
            sys.exit(f"缺失、空文件或链接路径  {path}")
    if a.samefile(b):
        sys.exit(f"两侧是同一个文件  {a}")
    if a.suffix==".pdf":
        n = 10 if name=="candidates.pdf" else 1
        text = pdf_output(a,"text")
        if len([s for s in text.split(b"\f") if s.strip()])!=n or text!=pdf_output(b,"text"):
            sys.exit(f"PDF 页数或文字不同  {a}")
        if pdf_output(a,"pixels")!=pdf_output(b,"pixels"):
            sys.exit(f"PDF 渲染不同  {a}")
        pages += n
        documents += 1
    else:
        if not equal_bytes(a,b):
            sys.exit(f"内容不同  {a}  与  {b}")
        if name.endswith((".tsv",".tsv.gz")):
            tables += 1
        else:
            graphics += 1
if (tables,graphics,documents,pages)!=(43,17,9,18):
    sys.exit("验收清单与 V2 输出范围不一致")
print("PASS 66 comparison", left_run, "vs", "legacy" if legacy else "V2", right_run,
      "43 tables, 17 SVG/PNG/HTML, 9 PDF files, 18 pages")
