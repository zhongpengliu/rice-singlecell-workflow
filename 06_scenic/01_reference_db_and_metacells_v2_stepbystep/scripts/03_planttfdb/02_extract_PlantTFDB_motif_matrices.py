#!/usr/bin/env python3
"""03-2：解析 PlantTFDB MEME 文件，取出每个 Matrix_id 的概率矩阵，核对共用矩阵。

输入（config.yaml）：inputs.plant_meme、outputs.plant_records。
输出（config.yaml）：outputs.plant_matrices；查看 02_MEME_inventory.tsv 和 02_summary.txt。

v2 审查后的改动：
- 新增 MEME 文件头检查：ALPHABET 必须是 ACGT（决定 A/C/G/T 列顺序），alength 必须为 4。
- 矩阵行读取改为“跳过空行、读满 w 行”，并校验 w 与实际行数一致（旧版遇到空行会直接报错）。
- 审计表增加 E 值、含 0 的格子数、平均信息量（bit/位点），方便判断退化或过硬的 motif。
- 矩阵内容不改：MEME 已是逐位置概率（行和约 1），这里原样保存，04 再统一缩放。
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config_utils import load_config, new_output_dir

cfg = load_config()
step_out = new_output_dir(cfg["outputs"]["plant_matrices"])

import csv
import gzip
import math
import re
from collections import defaultdict


def info_content(row):
    """单个位置的信息量（bit），背景按均匀 0.25 计算，只用于审计。"""
    return 2.0 + sum(p * math.log2(p) for p in row if p > 0)


def read_meme(path):
    """返回 (文件头信息, motif 列表)。每个 motif 含 gene、Matrix_id、w、nsites、E、矩阵。"""
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        lines = [line.rstrip("\n") for line in handle]

    header = {"alphabet": None, "strands": None}
    for line in lines:
        if line.startswith("MOTIF "):
            break
        if line.startswith("ALPHABET="):
            header["alphabet"] = line.split("=", 1)[1].strip()
        elif line.startswith("strands:"):
            header["strands"] = line.split(":", 1)[1].strip()
    if header["alphabet"] != "ACGT":
        raise ValueError(f"MEME 字母表不是 ACGT：{header['alphabet']!r}，列顺序无法确定")

    entries = []
    index = 0
    while index < len(lines):
        if not lines[index].startswith("MOTIF "):
            index += 1
            continue
        fields = lines[index].split()
        if len(fields) != 3:
            raise ValueError(f"无法解析 MOTIF 行：{lines[index]}")
        source_gene, matrix_id = fields[1:]

        index += 1
        while index < len(lines) and "letter-probability matrix:" not in lines[index]:
            if lines[index].startswith("MOTIF "):
                raise ValueError(f"{source_gene} / {matrix_id} 缺少概率矩阵")
            index += 1
        if index == len(lines):
            raise ValueError(f"{source_gene} / {matrix_id} 缺少概率矩阵")

        meta = lines[index]
        alength = re.search(r"\balength=\s*(\d+)", meta)
        width = re.search(r"\bw=\s*(\d+)", meta)
        nsites = re.search(r"\bnsites=\s*([0-9.eE+-]+)", meta)
        evalue = re.search(r"\bE=\s*([0-9.eE+-]+)", meta)
        if not (alength and width and nsites):
            raise ValueError(f"无法读取 {matrix_id} 的 alength / w / nsites：{meta}")
        if int(alength.group(1)) != 4:
            raise ValueError(f"{matrix_id} 的 alength 不是 4")
        width = int(width.group(1))

        matrix = []
        index += 1
        while index < len(lines) and len(matrix) < width:
            text = lines[index].strip()
            index += 1
            if not text:
                continue
            values = [float(value) for value in text.split()]
            if len(values) != 4:
                raise ValueError(f"{matrix_id} 的矩阵行不是 A/C/G/T 四列：{text}")
            if not all(math.isfinite(v) and v >= 0 for v in values):
                raise ValueError(f"{matrix_id} 含非法概率")
            # MEME 保留 6 位小数，行和会在 0.999999–1.000001 之间浮动
            if not math.isclose(sum(values), 1.0, rel_tol=0, abs_tol=2e-5):
                raise ValueError(f"{matrix_id} 某位置概率和不为 1：{sum(values)}")
            matrix.append(values)
        if len(matrix) != width:
            raise ValueError(f"{matrix_id} 的实际行数 {len(matrix)} 与 w={width} 不一致")

        entries.append({
            "source_gene_id": source_gene,
            "matrix_id": matrix_id,
            "nsites": float(nsites.group(1)),
            "evalue": evalue.group(1) if evalue else "NA",
            "matrix": matrix,
        })
    return header, entries


meme_file = Path(cfg["inputs"]["plant_meme"])
relations_file = Path(cfg["outputs"]["plant_records"]) / "01_motif_TF_records.tsv"
inventory_out = step_out / "02_MEME_inventory.tsv"
matrices_out = step_out / "02_motif_matrices.tsv"
summary_out = step_out / "02_summary.txt"

for path in (meme_file, relations_file):
    if not path.is_file():
        raise FileNotFoundError(f"找不到输入文件：{path}")

with relations_file.open(newline="", encoding="utf-8-sig") as handle:
    relations = list(csv.DictReader(handle, delimiter="\t"))

header, entries = read_meme(meme_file)

# MEME 中的 (TF, Matrix_id) 必须与 01 的信息表一一对应
expected_pairs = {(x["source_gene_id"], x["matrix_id"]) for x in relations}
observed = [(x["source_gene_id"], x["matrix_id"]) for x in entries]
if len(observed) != len(set(observed)):
    raise ValueError("MEME 中存在重复的 TF–Matrix_id 记录")
if expected_pairs != set(observed):
    raise ValueError(
        "MEME 与 Step 1 关系不一致："
        f"MEME 缺少 {len(expected_pairs - set(observed))}；"
        f"MEME 多出 {len(set(observed) - expected_pairs)}"
    )

# 同一个 Matrix_id 可以注释给多个 TF（同家族旁系同源），但矩阵数值必须完全一致
by_matrix = defaultdict(list)
for entry in entries:
    by_matrix[entry["matrix_id"]].append(entry)

unique_matrices = {}
for matrix_id, group in by_matrix.items():
    first = group[0]["matrix"]
    if any(entry["matrix"] != first for entry in group[1:]):
        raise ValueError(f"同一 Matrix_id {matrix_id} 出现不同数学矩阵")
    unique_matrices[matrix_id] = first

with inventory_out.open("w", newline="", encoding="utf-8") as handle:
    fields = ["source_gene_id", "matrix_id", "motif_length", "nsites", "evalue",
              "zero_cells", "mean_IC_bits", "TF_count_for_matrix", "shared_matrix"]
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    for entry in entries:
        mat = entry["matrix"]
        count = len(by_matrix[entry["matrix_id"]])
        writer.writerow({
            "source_gene_id": entry["source_gene_id"],
            "matrix_id": entry["matrix_id"],
            "motif_length": len(mat),
            "nsites": f"{entry['nsites']:g}",
            "evalue": entry["evalue"],
            "zero_cells": sum(v == 0 for row in mat for v in row),
            "mean_IC_bits": f"{sum(info_content(r) for r in mat) / len(mat):.3f}",
            "TF_count_for_matrix": count,
            "shared_matrix": "yes" if count > 1 else "no",
        })

with matrices_out.open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=["matrix_id", "position", "A", "C", "G", "T"],
                            delimiter="\t")
    writer.writeheader()
    for matrix_id in sorted(unique_matrices):
        for position, values in enumerate(unique_matrices[matrix_id], start=1):
            writer.writerow({"matrix_id": matrix_id, "position": position,
                             **{b: f"{v:.9g}" for b, v in zip("ACGT", values)}})

shared_ids = sorted(m for m, g in by_matrix.items() if len(g) > 1)
widths = [len(m) for m in unique_matrices.values()]
nsites = [e["nsites"] for e in entries]
zero_motifs = sum(any(v == 0 for r in m for v in r) for m in unique_matrices.values())
summary_lines = [
    f"MEME 文件头：ALPHABET={header['alphabet']}；strands={header['strands']}",
    f"MEME 中的 TF–motif 记录：{len(entries)}",
    f"不同 Matrix_id：{len(unique_matrices)}",
    f"被多个 TF 共用的 Matrix_id：{len(shared_ids)}（{','.join(shared_ids)}）",
    f"共用矩阵涉及的 TF–motif 记录：{sum(len(by_matrix[x]) for x in shared_ids)}",
    "共用 Matrix_id 的数学矩阵一致：是",
    f"motif 长度范围：{min(widths)}–{max(widths)}",
    f"nsites 范围：{min(nsites):g}–{max(nsites):g}（04 不使用 nsites，统一缩放到 1000）",
    f"含概率为 0 格子的唯一矩阵：{zero_motifs}/{len(unique_matrices)}",
]
summary_out.write_text("\n".join(summary_lines) + "\n", encoding="utf-8")
print("\n".join(summary_lines))
print(f"MEME 审计表：{inventory_out}")
print(f"唯一矩阵长表：{matrices_out}")
