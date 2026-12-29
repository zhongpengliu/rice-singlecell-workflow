"""第 56 步。只读比较两版源码和 RC1 正式文件。成功时末行显示 PASS。"""
from pathlib import Path
from zipfile import ZipFile
import sys

# 传入已迁移的原始 v4.0.0 目录。比对依据在该目录的 versions 下。
if len(sys.argv) != 2:
    sys.exit("用法  python 05_tests/check_analysis_copy.py /path/to/workflow_scenic_v4.0.0_analysis")
NEW = Path(sys.argv[1]).absolute()
if NEW.resolve() != NEW or not NEW.is_dir():
    sys.exit("FAIL  请指定不含链接的正式分析目录。")
HERE = NEW / "versions" / "56_analysis"
OLD = NEW.parent / "workflow_scenic_v4_rc1"
MODULES = ("01_reference", "02_database", "03_expression", "04_network",
           "05_tests", "06_downstream", "07_validation")


def require(ok, message):
    if not ok:
        raise SystemExit("FAIL  " + str(message))


def source(root, archive, count):
    # 先查原始压缩包中的全部源码。两版文件名和大小可能不同。
    names = set()
    with ZipFile(str(HERE / "origin" / archive)) as z:
        for entry in z.infolist():
            name = Path(entry.filename).relative_to("workflow_scenic")
            path = root / name
            require(".." not in name.parts and path.resolve() == path and path.is_file(), path)
            require(path.read_bytes() == z.read(entry), path)
            if root == NEW:
                require((path.stat().st_mode ^ (entry.external_attr >> 16)) & 0o111 == 0, path)
            names.add(name)
    require(len(names) == count, archive)
    print("PASS  {}  {} 份源码".format(root.name, len(names)))
    return names


def data(root, code, module):
    # 从原始目录去掉源码。只在 RC1 侧排除教学输出和未修正的 ctx 对照。
    names = set()
    folder = root / module
    require(folder.is_dir() and not folder.is_symlink(), folder)
    for path in folder.rglob("*"):
        require(not path.is_symlink(), path)
        if path.is_dir():
            continue
        require(path.is_file(), path)
        name = path.relative_to(root)
        if name in code:
            continue
        if root == OLD:
            if name.as_posix().startswith(("05_tests/results/",
                                          "02_database/database_validation/ctx_test/original/")):
                continue
            if module == "03_expression" and "example" in name.parts:
                continue
        names.add(name)
    return names


def compare(a, b):
    # 按块读取，能检查同样大小的文件。大文件也只占用少量内存。
    stat = b.stat()
    require(not a.samefile(b) and stat.st_nlink == 1, b)
    require(stat.st_mode & 0o077 == 0, b)
    require(a.stat().st_size == stat.st_size > 0, b)
    with a.open("rb") as original, b.open("rb") as copy:
        while True:
            block = original.read(4 * 1024 * 1024)
            require(block == copy.read(4 * 1024 * 1024), b)
            if not block:
                return stat.st_size


def main():
    require(NEW.name == "workflow_scenic_v4.0.0_analysis" and OLD.resolve() == OLD, NEW)
    require(NEW.stat().st_mode & 0o077 == 0, NEW)
    old_code = source(OLD, "workflow_scenic_step53_source.zip", 244)
    new_code = source(NEW, "workflow_scenic_v4.0.0_source.zip", 245)
    total = size = 0
    for module in MODULES:
        expected = data(OLD, old_code, module)
        actual = data(NEW, new_code, module)
        if expected != actual:
            raise SystemExit("FAIL  缺少 {}  多出 {}".format(
                sorted(expected - actual)[:5], sorted(actual - expected)[:5]))
        nbytes = sum(compare(OLD / f, NEW / f) for f in sorted(expected))
        print("PASS  {}  {} 个文件  {} 字节".format(module, len(actual), nbytes), flush=True)
        total += len(actual)
        size += nbytes
    require((total, size) == (3378, 13841741718), (total, size))
    print("PASS  56  {} 个文件独立且逐字节相同，共 {} 字节".format(total, size))


if __name__ == "__main__":
    main()
