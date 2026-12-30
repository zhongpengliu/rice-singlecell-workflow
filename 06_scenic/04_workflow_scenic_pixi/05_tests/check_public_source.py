"""第 67 步。安装前，从干净的工作流根目录运行 python3 -I -B 05_tests/check_public_source.py。
检查待分发文件、入口和跨模块输入清单。只读，不安装环境、不启动任何分析。
"""
import ast
from pathlib import Path
import re
import subprocess
import unicodedata
from functools import lru_cache
import sys
from urllib.parse import unquote


def require(ok, message):
    if not ok:
        sys.exit("FAIL  " + str(message))


@lru_cache(maxsize=None)
def anchors(doc):
    # 核对本项目普通 Markdown 标题链接，保留中文、字母和数字。
    names = set()
    for title in re.findall(r"^#{1,6} (.+)$", doc.read_text(encoding="utf-8"), re.M):
        label = re.sub(r"\[([^]]+)\]\([^)]+\)", r"\1", title).strip().lower()
        slug = "".join(c for c in label if c in " -_" or unicodedata.category(c)[0] in "LMN")
        names.add(slug.replace(" ", "-"))
    return names


if len(sys.argv) != 1:
    sys.exit("用法  python3 -I -B 05_tests/check_public_source.py")
root = Path(__file__).resolve().parents[1]
require(Path.cwd() == root, "请在含 pixi.toml 的工作流根目录执行")
exporter = Path("00_environment/07_new_version.sh")
require(exporter.is_file() and exporter.resolve() == root/exporter, "导出脚本缺失或指向链接")
# 只读取第 07 步公开清单。第 53 步另用目录与文件类型独立比对两份源码。
names = subprocess.check_output(["bash", str(exporter), "--list"]).decode().splitlines()
files = {Path(n) for n in names}
require(len(files) == len(names) == 368, "请核对本版本的 368 份源码与清单重复项")
folders = {d for p in files for d in p.parents}
for p in Path(".").rglob("*"):
    require(not p.is_symlink() and p in (folders if p.is_dir() else files),
            f"存在链接或额外内容 {p}。已安装项目请先在同级目录导出干净副本。")

candidate = Path("09_candidate_prioritization/v2")
require(len([p for p in files if candidate in p.parents]) == 57, "09 V2 源码范围")
private = re.compile(r"/(?:Users|public/home)/[^/\s]+/|-----BEGIN [A-Z ]*PRIVATE KEY-----|gh[pousr]_[A-Za-z0-9]{36,}")
for p in sorted(files):
    require(not p.is_absolute() and ".." not in p.parts and p.resolve() == root/p, p)
    require(p.is_file() and p.stat().st_size > 0 and p.stat().st_nlink == 1, f"缺失、空文件或硬链接 {p}")
    text = p.read_text(encoding="utf-8")
    require(not private.search(text), f"发现本机路径或疑似凭据 {p}")
    if candidate in p.parents:
        require(not re.search(r"LOC_Os\d{2}g\d{5}", text), f"请移除实际候选编号 {p}")
    if p.suffix == ".md":
        for ref in re.findall(r"\]\(([^)\s]+)\)",text):
            if "://" in ref:
                continue
            target, _, anchor = unquote(ref).partition("#")
            resolved = (p.parent/target).resolve() if target else p.resolve()
            require(root in resolved.parents and resolved.is_file(), f"本地链接错误 {p} -> {ref}")
            if anchor and resolved.suffix == ".md":
                require(anchor in anchors(resolved), f"章节链接错误 {p} -> {ref}")
    if p.suffix == ".sh":
        subprocess.run(["bash","-n",str(p)],check=True)

# 从入口的字面量清单读路径，不导入执行第 66 步，不要求本机已有数据。
preflight = candidate/"step66_review/scripts/check_inputs.py"
tree = ast.parse(preflight.read_text(encoding="utf-8"))
paths = [ast.literal_eval(x.value) for x in tree.body if isinstance(x, ast.Assign)
         and len(x.targets)==1 and getattr(x.targets[0],"id","")=="files"]
require(len(paths)==1 and len(paths[0])==27, "第 66 步输入清单")
doc = candidate/"docs/inputs.md"
entries = re.findall(r"^\| \d+ \| `([^`]+)` \| .*? \| \[([^]]+)\]\(([^)]+)\) \|$",
                     doc.read_text(encoding="utf-8"),re.M)
require(len(entries)==27 and {item[0] for item in entries} == set(paths[0]), "输入文档与检查脚本不一致")
for path,label,ref in entries:
    script = (doc.parent/ref).resolve()
    module = Path(path).parts[0]
    require(script.name==label and script.is_file() and root/module in script.parents and script.suffix in (".py",".R"),
            f"上游脚本与模块不符 {path}")

commands = (candidate/"docs/commands.md").read_text(encoding="utf-8")
listed = []
for folder in sorted(candidate.glob("step6[1-5]_*")):
    steps = (folder/"README.md").read_text(encoding="utf-8")
    for cmd in re.findall(r"^pixi run .+$",steps,re.M):
        listed.append(cmd)
        require(cmd in commands.splitlines(), f"统一命令页缺少 {cmd}")
        names = [p for p in cmd.split() if p.endswith((".py",".R"))]
        require(len(names)==1 and Path(names[0]) in files, f"命令入口缺失 {cmd}")
order = [t for t in commands.splitlines() if t.startswith("pixi run ") and "/step66_review/" not in t]
require(len(order)==32 and listed==order, "请核对第 61–65 步的 32 条处理与复检命令及其顺序")
print("PASS 67  368 source files, 10 modules, 57 V2 files, 27 input links, 32 commands")
