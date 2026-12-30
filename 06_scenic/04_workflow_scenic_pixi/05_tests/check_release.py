"""第 53 步。只读核对新导出的项目目录，完成后查看 PASS 和文件数。"""

import ast
from pathlib import Path
import re
import subprocess
import sys
import tomllib
from urllib.parse import unquote

import yaml


# 独立按源码目录和文件类型取清单，跳过原项目中的环境、结果和备份。
def source_files(root):
    patterns = [
        ".gitignore", ".gitattributes", "*.md", "CITATION.cff", "pixi.toml", "pixi.lock",
        "00_environment/*.sh", "00_environment/*.md", "0[0-8]_*/README.md",
        "0[0-8]_*/docs/*.md", "0[0-8]_*/scripts/*.py", "0[0-8]_*/scripts/*.R", "0[0-8]_*/tables/*.tsv",
        "05_tests/53_release.md", "05_tests/check_release.py",
        "05_tests/56_analysis.md", "05_tests/check_analysis_copy.py",
        "08_sample_audit/.gitignore", "08_sample_audit/step*/.gitignore",
        "08_sample_audit/step*/README.md", "08_sample_audit/step*/docs/*.md",
        "08_sample_audit/step*/scripts/*.py", "08_sample_audit/step*/scripts/*.R",
        "05_tests/67_integration.md", "05_tests/check_public_source.py",
        "09_candidate_prioritization/.gitignore", "09_candidate_prioritization/README.md",
        "09_candidate_prioritization/v2/.gitignore", "09_candidate_prioritization/v2/README.md",
        "09_candidate_prioritization/v2/docs/*.md", "09_candidate_prioritization/v2/step*/.gitignore",
        "09_candidate_prioritization/v2/step*/README.md", "09_candidate_prioritization/v2/step*/docs/*_rules.md",
        "09_candidate_prioritization/v2/step65_visualization/docs/65_methods.md",
        "09_candidate_prioritization/v2/step*/scripts/*.py", "09_candidate_prioritization/v2/step*/scripts/*.R",
        "09_candidate_prioritization/v2/step65_visualization/scripts/report65.html",
        "05_tests/validation/*.md", "05_tests/validation/expected.tsv",
        "05_tests/database/genes.fa", "05_tests/database/motifs.txt",
        "05_tests/database/motifs/*.cb", "05_tests/pyscenic/tfs.txt",
        "05_tests/pyscenic/motifs.tbl",
    ]
    for folder in ("database", "expression", "network", "pyscenic", "r", "validation"):
        patterns.extend([f"05_tests/{folder}/*.py", f"05_tests/{folder}/*.R"])
    return {p.relative_to(root) for pattern in patterns for p in root.glob(pattern)}


def check_copy(root, copy):
    expected = source_files(root)
    if len(expected) != 368:
        sys.exit(f"FAIL  原项目应有 368 份源码文件，实际找到 {len(expected)} 份。请确认版本。")
    folders = {folder for name in expected for folder in name.parents}
    for p in copy.rglob("*"):
        name = p.relative_to(copy)
        if p.is_symlink() or name not in (folders if p.is_dir() else expected):
            sys.exit(f"FAIL  副本中有链接或额外内容 {name}。请在安装前检查。")

    for name in sorted(expected):
        original, new = root / name, copy / name
        if original.resolve() != original or not original.is_file() or not new.is_file():
            sys.exit(f"FAIL  文件缺失或来源为链接 {name}")
        if new.samefile(original) or new.read_bytes() != original.read_bytes():
            sys.exit(f"FAIL  文件未独立复制或内容不同 {name}")
        if (new.stat().st_mode ^ original.stat().st_mode) & 0o111:
            sys.exit(f"FAIL  执行权限不同 {name}")
        if new.suffix == ".py":
            ast.parse(new.read_text(), filename=str(name))
        if new.suffix == ".sh":
            subprocess.run(["bash", "-n", str(new)], check=True)
        if new.suffix == ".md":
            for link in re.findall(r"\]\(([^)\s]+)\)", new.read_text()):
                path = unquote(link.split("#")[0])
                if path and "://" not in path:
                    target = (new.parent / path).resolve()
                    if not target.is_relative_to(copy) or not target.exists():
                        sys.exit(f"FAIL  {name} 的链接不存在或指向项目外 {link}")
    return len(expected)


def check_versions(copy):
    manifest = tomllib.loads((copy / "pixi.toml").read_text())
    citation = yaml.safe_load((copy / "CITATION.cff").read_text())
    version = manifest["workspace"]["version"]
    if version != "4.0.0" or citation["version"] != version:
        sys.exit("FAIL  请核对 pixi.toml 和 CITATION.cff 的项目版本。")
    lock = yaml.safe_load((copy / "pixi.lock").read_text())
    for env in ("base", "database", "pyscenic", "r"):
        packages = lock["environments"][env]["packages"]["linux-64"]
        if not packages:
            sys.exit(f"FAIL  锁文件缺少 {env} 的 Linux 软件包。")
        if env == "base" and not any("/pybigwig-0.3.24-" in p["conda"] for p in packages):
            sys.exit("FAIL  base 未锁定 pyBigWig 0.3.24。")
    return version


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("用法  05_tests/check_release.py ../workflow_scenic_check")
    root = Path(__file__).resolve().parents[1]
    folder = Path(sys.argv[1])
    copy = folder.resolve()
    if folder.is_symlink() or not copy.is_dir() or copy == root or copy.parent != root.parent:
        sys.exit("FAIL  请指定同一父目录下独立且未安装软件的源码副本。")
    count = check_copy(root, copy)
    version = check_versions(copy)
    print(f"PASS  53  {version}  {count} 个文件。下一步可在新目录中单独安装。")
