"""第 24 步。用正式筛选库和两张注释表测试 pyscenic ctx。只有网络与表达值为模拟数据。"""
import argparse
import os
import shutil
import subprocess
import sys
from importlib.metadata import distribution
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

DB = Path(__file__).resolve().parents[1]
LIB = DB / "cistarget_filtered"
RANKING = LIB / "MSU7_TSS_up2000_down500.variable.genes_vs_motifs.rankings.feather"
OUT = DB / "database_validation"

# 用指定矩阵的前 30 个基因制造富集信号。最后一行仅借用第一行的排名做阴性对照。
CONTROLS = {
    "LOC_Os05g41070": "CISBP_M00023_3_10",  # A，日本晴 DNA
    "LOC_Os03g25430": "CISBP_M02584_3_10",  # B，PBM
    "LOC_Os07g44200": "CISBP_M02584_3_10",  # C，与上行共用矩阵
    "LOC_Os10g41130": "CISBP_M07530_3_10",  # C，跨物种转移
    "LOC_Os07g04670": "JASPAR_MA2501_1",   # B，PlantTFDB 名单外
    "LOC_Os03g04070": "CISBP_M00023_3_10",  # 无注释
}


def make_inputs(folder):
    ranks = pd.read_feather(RANKING, use_threads=False).set_index("motifs")
    if ranks.shape != (1330, 55986) or not ranks.index.is_unique or not ranks.columns.is_unique:
        raise ValueError("请核对第 23 步的正式筛选库。")
    ranks = ranks.drop(columns=list(CONTROLS))
    edges = []
    for tf, motif in CONTROLS.items():
        targets = ranks.loc[motif].nsmallest(30).index
        edges.extend((tf, target, 1.0) for target in targets)
    network = pd.DataFrame(edges, columns=["TF", "target", "importance"])
    network.to_csv(folder / "simulated_edges.tsv", sep="\t", index=False)

    # 20 个模拟细胞。共同递增的信号加上小幅变化，让每条边都有正相关。
    genes = sorted(set(network.target) | set(CONTROLS))
    values = [[5 * i + (i * j) % 7 for j in range(1, len(genes) + 1)] for i in range(1, 21)]
    expr = pd.DataFrame(values, index=[f"sim{i:02d}" for i in range(1, 21)], columns=genes)
    expr.to_csv(folder / "simulated_expression.csv", index_label="cell")


def aligned_copy(parent):
    """只在临时包副本中恢复富集矩阵的行顺序。版本或代码不符立即停止。"""
    dist = distribution("pyscenic")
    if dist.version != "0.12.1":
        raise ValueError("此行顺序修正仅适用于项目锁定的 pySCENIC 0.12.1。")
    package = parent / "pyscenic"
    shutil.copytree(dist.locate_file("pyscenic"), package,
                    ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    source = package / "transform.py"
    code = source.read_text()
    anchor = '        ~annotated_features.index.duplicated(keep="last")\n    ]\n'
    if code.count(anchor) != 1 or anchor + "    annotated_features_idx = (" not in code:
        raise ValueError("未找到唯一的注释去重位置，请核对 pySCENIC 源码。")
    # 后续布尔筛选按位置选择曲线，必须先把注释行放回同一 TF–motif 顺序。
    restore = "    annotated_features = annotated_features.loc[enriched_features.index]\n"
    source.write_text(code.replace(anchor, anchor + restore))


def run_ctx(folder, table, output, mode):
    # 直接调用当前 Pixi 环境的命令。55,986 个基因的 5% 约为 2,799，排名范围取 5,000。
    cli = Path(sys.executable).with_name("pyscenic")
    env = dict(os.environ, PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1",
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               NUMBA_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
    env.pop("PYTHONPATH", None)
    env.pop("PYTHONHOME", None)
    if mode == "aligned":
        env["PYTHONPATH"] = str(folder.parent)
    subprocess.run([
        cli, "ctx", folder / "simulated_edges.tsv", RANKING,
        "--annotations_fname", LIB / table,
        "--expression_mtx_fname", folder / "simulated_expression.csv",
        "--mode", "dask_multiprocessing", "--num_workers", "1",
        "--rank_threshold", "5000", "--auc_threshold", "0.05",
        "--nes_threshold", "3.0", "--min_genes", "20", "--output", folder / output,
    ], check=True, env=env)
    result = pd.read_csv(folder / output, sep="\t", header=[0, 1], index_col=[0, 1])
    expected = {(tf, motif) for tf, motif in CONTROLS.items() if tf != "LOC_Os03g04070"}
    if output == "ctx_experimental.tsv":
        expected = {pair for pair in expected if pair[0] not in {"LOC_Os07g44200", "LOC_Os10g41130"}}
    if set(result.index) != expected:
        raise ValueError(f"{table} 的对照配对不符，差异 {set(result.index) ^ expected}")
    print(f"{table}  {len(result)} 行，{len(expected)} 个不同配对。", flush=True)


def main(mode):
    dest = OUT / "ctx_test" / mode
    if dest.exists() or dest.is_symlink() or dest.parent.is_symlink():
        raise ValueError(f"{dest} 已存在，停止。请使用 check_database_validation.py --ctx {mode}。")
    # 先用两份名单核实 6 个对照的身份。ctx 本身只读取排名库和一张注释表。
    annotated = (OUT / "annotated_tfs.txt").read_text().splitlines()
    lab = (OUT / "experimental_tfs.txt").read_text().splitlines()
    if (len(set(annotated)) != 771 or len(set(lab)) != 28
            or set(CONTROLS) - set(annotated) != {"LOC_Os03g04070"}
            or set(CONTROLS) & set(lab) != {"LOC_Os05g41070", "LOC_Os03g25430", "LOC_Os07g04670"}):
        raise ValueError("请先独立复检第 24 步 TF 名单。")
    if mode == "original":
        print("原版仅供对照。本版预试发现靶基因错位，不可直接用于下游。", flush=True)
    else:
        print("本次用临时副本恢复注释行顺序，不改变已安装的软件。", flush=True)
    dest.parent.mkdir(exist_ok=True)
    # 两次使用完全相同的模拟输入。任一命令出错都不发布半套结果。
    with TemporaryDirectory(dir=OUT, prefix=".ctx-") as tmp:
        folder = Path(tmp) / mode
        folder.mkdir()
        if mode == "aligned":
            aligned_copy(folder.parent)
        make_inputs(folder)
        run_ctx(folder, "motif_annotations.tbl", "ctx_main.tsv", mode)
        run_ctx(folder, "motif_annotations_experimental.tbl", "ctx_experimental.tsv", mode)
        subprocess.run(["mv", "-nT", folder, dest], check=True)
        if folder.exists():
            raise ValueError(f"{dest} 已存在，未覆盖。")
    print(f"已写入 {dest}。仅核对了配对，请另行运行 check_database_validation.py --ctx {mode}。")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["original", "aligned"], help="原版或临时恢复注释行顺序的副本")
    args = parser.parse_args()
    try:
        main(args.mode)
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as error:
        raise SystemExit(f"FAIL  24  {error}")
