"""第 21 步。将第 20 步入选的 MEME 概率矩阵逐个写入 02_database/clusterbuster/。"""
import argparse
import re
import subprocess
from decimal import Decimal
from pathlib import Path
from tempfile import TemporaryDirectory

from selection_inputs import DATABASE, ERRORS, OUTPUT as INPUT, SELECTED, require, rows

OUTPUT = DATABASE / "clusterbuster"
SCALE = 1000  # 每个位点四列合计 1000，沿用旧流程的刻度，不取整。


def selected_ids():
    # 同一矩阵可对应多个 TF，只按矩阵编号输出一次。
    pairs = set()
    for row in rows(INPUT / "selected_pairs.tsv", SELECTED):
        key = row["motif_id"], row["gene_id"]
        require(key not in pairs and re.fullmatch(r"LOC_Os[0-9]{2}g[0-9]{5}", key[1]),
                f"入选配对重复或基因编号有误 {key}")
        pairs.add(key)
    names = {mid for mid, gene in pairs}
    require(len(pairs) == 9873 and len(names) == 1331 and len({gene for mid, gene in pairs}) == 771,
            "配对或编号数量异常，请先复检第 20 步。")
    return sorted(names)


def convert():
    ids = selected_ids()
    header, *blocks = (INPUT / "selected.meme").read_text().split("MOTIF ")
    require(header == "MEME version 4\n\nALPHABET= ACGT\n\nstrands: + -\n\n",
            "请检查 selected.meme 的文件头、碱基顺序和链方向。")
    require(len(blocks) == len(ids), "入选矩阵数与配对表不符。")

    matrices = {}
    positions = 0
    for expected, block in zip(ids, blocks):
        name, params, *lines = block.rstrip("\n").splitlines()
        require(name == expected and re.fullmatch(r"[A-Za-z0-9_]+", name),
                f"编号或顺序与配对表不符，预期 {expected}，实际 {name}")
        require(lines and params == f"letter-probability matrix: alength= 4 w= {len(lines)}",
                f"{name} 矩阵宽度或列数有误。")

        # 保留第 20 步的位点顺序和 A/C/G/T 四列。14 位小数乘 1000 后用 11 位即可精确表示。
        output = [">" + name]
        for pos, line in enumerate(lines, 1):
            values = line.split()
            require(len(values) == 4 and all(re.fullmatch(r"[01]\.[0-9]{14}", v) for v in values),
                    f"{name} 第 {pos} 行需要四个非负的 14 位小数。")
            probs = [Decimal(v) for v in values]
            require(sum(probs) == 1, f"{name} 第 {pos} 行概率和不为 1。")
            output.append("\t".join(f"{p * SCALE:.11f}" for p in probs))
        matrices[name] = "\n".join(output) + "\n"
        positions += len(lines)
    require(positions == 16618, "总位点数与第 20 步不符。")
    return matrices


def main():
    require(not OUTPUT.exists() and not OUTPUT.is_symlink(),
            f"{OUTPUT} 已存在，停止。请单独运行 check_clusterbuster.py。")
    matrices = convert()

    # 先写齐文件再整体移入，避免中断时出现半套结果。并发运行时不覆盖先完成的目录。
    with TemporaryDirectory(dir=DATABASE, prefix=".clusterbuster-") as tmp:
        folder = Path(tmp) / "clusterbuster"
        motifs = folder / "motifs"
        motifs.mkdir(parents=True)
        with (folder / "motifs.txt").open("x") as listing:
            for name, matrix in matrices.items():
                with (motifs / f"{name}.cb").open("x") as f:
                    f.write(matrix)
                listing.write(name + "\n")
        subprocess.run(["mv", "-nT", folder, OUTPUT], check=True)
        require(not folder.exists(), f"{OUTPUT} 已存在，未覆盖。")
    print(f"PASS  21  已写入 {len(matrices):,} 个 .cb 和 {OUTPUT / 'motifs.txt'}。请单独复检。")


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    try:
        main()
    except ERRORS + (subprocess.CalledProcessError,) as error:
        raise SystemExit(f"FAIL  21  {error}")
