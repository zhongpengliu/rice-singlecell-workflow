"""第 33 步。为完整正调控集合评分，结果为 metacell × regulon 的 auc.csv。"""
import argparse
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

from pyscenic.aucell import aucell
from pyscenic.cli.utils import load_exp_matrix
from read_regulons import read_regulons


def run(args):
    if args.out.exists() or args.out.is_symlink():
        raise FileExistsError(f"{args.out} 已存在，请复检或换新目录。")
    if args.workers < 1 or args.loom.suffix != ".loom":
        raise ValueError("请输入 Loom 文件和正整数 worker 数。")
    expr = load_exp_matrix(str(args.loom))
    regulons = read_regulons(args.ctx)
    missing = {g for reg in regulons for g in reg.genes} - set(expr.columns)
    if missing or not expr.index.is_unique or not expr.columns.is_unique:
        raise ValueError(f"表达矩阵编号不符，缺少 {len(missing)} 个成员。")
    # 与原版 AUCell CLI 相同，种子 42，前 5%，成员等权。所有大小的 regulon 都评分。
    scores = aucell(expr, regulons, auc_threshold=0.05, noweights=True, normalize=False,
                    seed=42, num_workers=args.workers)
    if (not scores.index.equals(expr.index) or list(scores) != [r.name for r in regulons]
            or not ((scores >= 0) & (scores <= 1)).all().all()):
        raise ValueError("AUC 行列或数值异常。")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.out.parent) as tmp:
        result = Path(tmp) / "result"
        result.mkdir()
        scores.to_csv(result / "auc.csv", index_label="Cell")
        subprocess.run(["mv", "-nT", "--", result, args.out], check=True)
        if result.exists():
            raise FileExistsError("同名结果已存在。")
    print(f"已保存 {args.out / 'auc.csv'}，{len(scores)} 个 metacell × {len(regulons)} 个 regulon。")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("loom", type=Path)
    parser.add_argument("ctx", type=Path, help="第 32 步已复检的完整 ctx TSV")
    parser.add_argument("out", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    run(parser.parse_args())
