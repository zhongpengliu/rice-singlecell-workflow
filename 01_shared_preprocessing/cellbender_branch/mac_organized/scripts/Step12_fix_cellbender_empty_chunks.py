#!/usr/bin/env python3
"""Step 12：修复 CellBender MCKP 空分块；只修改当前激活环境。"""

import ast
import inspect
import shutil
from datetime import datetime
from pathlib import Path

from cellbender.remove_background import estimation


def patch_source(source):
    """只替换 MCKP 分块函数中的返回语句，避免改到其他函数。"""
    tree = ast.parse(source)
    cls = next(
        node for node in tree.body
        if isinstance(node, ast.ClassDef) and node.name == "MultipleChoiceKnapsack"
    )
    method = next(
        node for node in cls.body
        if isinstance(node, ast.FunctionDef) and node.name == "_gene_chunk_iterator"
    )
    lines = source.splitlines(keepends=True)
    block = "".join(lines[method.lineno - 1:method.end_lineno])
    old = "return gene_logic_arrays"
    new = "return [logic for logic in gene_logic_arrays if np.any(logic)]"

    if new in block:
        return source, False
    if block.count(old) != 1:
        raise RuntimeError("函数与已核对的版本不同，未修改任何文件。")

    # 只过滤空块，所有非空块及其后验记录保持不变。
    block = block.replace(old, new, 1)
    lines[method.lineno - 1:method.end_lineno] = [block]
    updated = "".join(lines)
    ast.parse(updated)
    return updated, True


def main():
    path = Path(inspect.getsourcefile(estimation)).resolve()
    source = path.read_text(encoding="utf-8")
    updated, changed = patch_source(source)

    if not changed:
        print("已经修复，无需重复修改：", path)
        return

    # 备份不以 .py 结尾，避免参与 CellBender 的源码哈希计算。
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S_%f")
    backup = path.with_name(path.name + ".before_empty_chunk_fix_" + stamp)
    shutil.copy2(path, backup)
    temporary = path.with_name(path.name + ".empty_chunk_fix_tmp")
    try:
        temporary.write_text(updated, encoding="utf-8")
        shutil.copymode(path, temporary)
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)

    print("备份：", backup)
    print("修复：", path)
    print("已跳过空分块；重新启动 CellBender 后生效。")


if __name__ == "__main__":
    main()
