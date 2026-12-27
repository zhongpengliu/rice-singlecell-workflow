"""第 21 步只读复检。逐行还原 .cb 并比较第 20 步原矩阵。可另用 cbust 测试模拟序列。"""
import argparse
import csv
import math
import re
import subprocess
from fractions import Fraction

from selection_inputs import DATABASE, ERRORS, OUTPUT as INPUT, SELECTED, require

OUTPUT = DATABASE / "clusterbuster"
MOTIFS = OUTPUT / "motifs"


def check_list():
    # 从 TF 配对表独立取得预期编号，检查清单和文件是否一一对应。
    with (INPUT / "selected_pairs.tsv").open() as f:
        reader = csv.reader(f, delimiter="\t")
        require(next(reader, []) == SELECTED, "第 20 步配对表表头不符。")
        pairs = [(mid, gid) for mid, gid, grade, basis, flag in reader]
    names = sorted({m for m, g in pairs})
    genes = {g for m, g in pairs}
    require(len(pairs) == len(set(pairs)) == 9873 and len(names) == 1331 and len(genes) == 771,
            "请复检第 20 步配对表。")
    require(all(re.fullmatch(r"[A-Za-z0-9_]+", m) for m in names)
            and all(re.fullmatch(r"LOC_Os[0-9]{2}g[0-9]{5}", g) for g in genes), "配对表编号有误。")

    listing = OUTPUT / "motifs.txt"
    require(OUTPUT.is_dir() and not OUTPUT.is_symlink() and set(OUTPUT.iterdir()) == {MOTIFS, listing},
            f"请检查输出目录 {OUTPUT}，应仅含 motifs/ 与 motifs.txt。")
    require(listing.is_file() and not listing.is_symlink()
            and listing.read_bytes() == "".join(m + "\n" for m in names).encode(),
            "motifs.txt 有缺失、重复、多余内容或顺序错误。")
    require(MOTIFS.is_dir() and not MOTIFS.is_symlink()
            and {p.name for p in MOTIFS.iterdir()} == {m + ".cb" for m in names},
            "motifs/ 文件与清单不一致。")
    return names


def check_matrices(names):
    # 另按空行拆分 MEME。用精确分数做除法，检查每个碱基及零值，不调用转换脚本。
    text = (INPUT / "selected.meme").read_text()
    parts = text.rstrip("\n").split("\n\n")
    require(parts[:3] == ["MEME version 4", "ALPHABET= ACGT", "strands: + -"]
            and len(parts) == len(names) + 3, "第 20 步 MEME 文件头或矩阵数异常。")
    positions = 0
    for name, block in zip(names, parts[3:]):
        title, params, *source = block.splitlines()
        width = re.fullmatch(r"letter-probability matrix: alength= 4 w= ([1-9][0-9]*)", params)
        require(title == "MOTIF " + name and width and int(width[1]) == len(source),
                f"请检查第 20 步 {name} 的编号、方向和长度。")

        path = MOTIFS / f"{name}.cb"
        require(path.is_file() and not path.is_symlink(), f"需要普通文件 {path}")
        header, *lines = path.read_bytes().decode("ascii").split("\n")
        require(header == ">" + name and lines[-1:] == [""] and len(lines) == len(source) + 1,
                f"{path.name} 表头、行数或结尾异常。")
        for pos, (original, line) in enumerate(zip(source, lines[:-1]), 1):
            fields = line.split("\t")
            require(len(fields) == 4 and all(re.fullmatch(r"(?:0|[1-9][0-9]{0,3})\.[0-9]{11}", v)
                                             for v in fields), f"{path.name} 第 {pos} 行格式有误。")
            values = [Fraction(v) for v in fields]
            probs = original.split()
            require(len(probs) == 4 and all(re.fullmatch(r"[01]\.[0-9]{14}", p) for p in probs)
                    and sum(values) == 1000 and [v / 1000 for v in values] == list(map(Fraction, probs)),
                    f"{path.name} 第 {pos} 行与第 20 步 A/C/G/T 不符。")
            positions += 1
    require(positions == 16618, "位点总数异常。")
    print(f"核对 {positions:,} 个位点，{positions * 4:,} 个还原概率全部一致。")


def test_cbust(names):
    # 只用第 04 步的四条模拟序列，按建库工具的参数逐个试读，不写评分文件。
    cbust = DATABASE.parent / "tools/database/cbust"
    fasta = DATABASE.parent / "05_tests/database/genes.fa"
    require(cbust.is_file() and fasta.is_file(), "请检查第 04 步外部工具和模拟序列。")
    version = subprocess.run([cbust, "-V"], capture_output=True, text=True, check=True)
    require("commit: 5911cd6" in version.stdout + version.stderr, "请检查第 04 步 cbust 版本。")
    genes = ["gene_A", "gene_B", "gene_C", "gene_D"]
    scans = [f"Scanning {gene} (96 bp)..." for gene in genes]
    reported = 0
    for name in names:
        command = [cbust, "-v", "-f", "4", "-c", "0.0", "-r", "10000", "-b", "0", "-t", "1",
                   MOTIFS / f"{name}.cb", fasta]
        result = subprocess.run(command, capture_output=True, text=True)
        # 无匹配时 -f 4 会连表头也不输出。用 -v 检查四条序列都确实扫描过。
        require(result.returncode == 0 and result.stderr.strip().splitlines() == scans,
                f"cbust 未完成四条模拟序列的扫描 {name}。{result.stderr.strip()}")
        if not result.stdout:
            continue
        header, *lines = result.stdout.splitlines()
        require(header == "# Sequence name\tScore" and lines, f"cbust 输出异常 {name}")
        seen = set()
        for line in lines:
            gene, score = line.split("\t")
            require(gene in genes and gene not in seen and math.isfinite(float(score)) and float(score) >= 0,
                    f"cbust 返回异常结果 {name} {line}")
            seen.add(gene)
        reported += 1
    require(reported > 0, "所有矩阵均无模拟得分，请检查第 04 步安装和模拟序列。")
    print(f"cbust 5911cd6 已逐个读取 {len(names):,} 个文件，其中 {reported} 个在模拟序列上报告得分。")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--test-cbust", action="store_true", help="另用第 04 步 cbust 和模拟序列测试全部文件")
    args = parser.parse_args()
    try:
        names = check_list()
        check_matrices(names)
        if args.test_cbust:
            test_cbust(names)
        print(f"PASS  21  {len(names):,} 个 .cb 与清单及第 20 步入选矩阵一致。")
    except ERRORS + (subprocess.CalledProcessError,) as error:
        raise SystemExit(f"FAIL  21  {error}")
