"""所有模块从同一份配置解析输入路径。仅显式列入 reuse_inputs 的产物读取外部版本。"""
import argparse
import json
from pathlib import Path
import sys
import yaml

# 键为下游输入名；值为上游输出目录键和实际生成的文件名。
PRODUCTS = {
    "tss_fasta": ("tss", "Rice_gene_tss.fasta"),
    "combined_reference": ("combined_final", ""),
    "rankings": ("rankings", "RiceCombined.genes_vs_motifs.rankings.feather"),
    "metacell_loom": ("metacells", "00-2.mc_mat_for_step1.loom"),
    "grn_tf_list": ("metacells", "Rice_motif_supported_TFs.txt"),
    "grn_adjacencies": ("grn", "01_GRNBoost2_adjacencies.tsv"),
    "ctx_regulons": ("ctx", "02_ctx_regulons.tsv"),
    "auc": ("aucell", "03_metacells_regulon_AUC.csv"),
    "metadata": ("metacells", "00-1.mc.metadata.csv"),
    "summary": ("summary", "04_regulon_summary.tsv"),
    "pairs": ("summary", "04_regulon_TF_target_pairs.tsv"),
}

def read_yaml(path):
    path = Path(path).absolute()
    with path.open(encoding="utf-8") as handle:
        cfg = yaml.safe_load(handle)
    cfg["project_root"] = str(path.parent)
    result = path.parent / cfg["result_dir"]
    for name, subdir in cfg["outputs"].items():
        if Path(subdir).is_absolute() or ".." in Path(subdir).parts:
            raise ValueError(f"outputs.{name} 必须是 result_dir 下的相对目录")
        cfg["outputs"][name] = str(result / subdir)
    reuse = cfg["reuse_inputs"] or {}
    if (set(reuse) - PRODUCTS.keys()) or (cfg["inputs"].keys() & PRODUCTS.keys()):
        raise ValueError("中间产物只可通过 reuse_inputs 的有效键指定，见 PRODUCTS")
    for value in [*cfg["inputs"].values(), *reuse.values(), *cfg["software"].values()]:
        if not Path(value).is_absolute():
            raise ValueError(f"外部输入和软件请填写绝对路径：{value}")
    for name, (step, filename) in PRODUCTS.items():
        cfg["inputs"][name] = reuse.get(name, str(Path(cfg["outputs"][step]) / filename))
    return cfg

def load_config():
    parser = argparse.ArgumentParser(description="只运行当前模块，完成后停止")
    parser.add_argument("--config", required=True, type=Path)
    return read_yaml(parser.parse_args().config)


def new_output_dir(path):
    path = Path(path)
    if path.exists():
        raise FileExistsError(f"输出目录已存在，停止：{path}。请检查旧结果，或在 config.yaml 指定新目录。")
    path.mkdir(parents=True)
    return path



if __name__ == "__main__":
    cfg = read_yaml(sys.argv[1])
    key = sys.argv[2]
    if key == "--json":
        print(json.dumps(cfg))
    elif key == "--check-cpus":
        step, allocated = sys.argv[3:]
        p = cfg["parameters"]
        required = {"rankings": p["rankings"]["threads"], "metacells": p["metacells"]["cores"],
                    "grn": p["grn"]["workers"] * p["grn"]["threads_per_worker"],
                    "ctx": p["ctx"]["workers"], "aucell": p["aucell"]["workers"]}.get(step, 1)
        if required > int(allocated):
            sys.exit(f"{step} 需要 {required} CPUs，Slurm 只分配了 {allocated}")
    else:
        value = cfg
        for part in key.split("."):
            value = value[part]
        print(value)
