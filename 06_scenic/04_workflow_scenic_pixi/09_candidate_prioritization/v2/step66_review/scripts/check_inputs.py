"""第 66 步入口核对。从含 pixi.toml 的项目根目录运行。只查输入和依赖，不启动第 61 步。"""
from pathlib import Path
import csv
import shutil
import subprocess
import sys

# 数据路径固定到已经验收的水稻图谱。二进制输入的完整性由 62A 和 R 复检逐项核对。
files = {
    "02_database/motif_selection/selected_pairs.tsv": "gene_id motif_id grade evidence_basis",
    "03_expression/metacells/rice/metacells.tsv": "metacell_id sample organ cell_type n_cells total_umi",
    "03_expression/metacells/rice/counts.rds": "",
    "03_expression/loom/rice/expression.loom": "",
    "04_network/aucell/rice/auc.csv": "Cell",
    "06_downstream/importance/rice/tf_target.tsv": "TF target is_self weight importance in_gmt",
    "06_downstream/rss/rice/rss_ranks.tsv": "grouping group regulon RSS rank",
    "06_downstream/correlations/rice/correlations.tsv": "TF target is_self tf_detected mean_target pearson spearman",
    "07_validation/integration/rice/all_edges.tsv": "TF target regulon grade included hits stability_flag tf_pos_p1_pass",
    "07_validation/integration/rice/robust_edges.tsv": "TF target stability_flag",
    "07_validation/dap/rice/edges.tsv": "TF target source status chrom",
    "07_validation/evidence/rice/graded_edges.tsv": "TF target grade supporting_gsms",
    "07_validation/enrichment/rice/match/matches.tsv": "TF target gene status",
    "07_validation/enrichment/rice/permute/by_tf.tsv": "TF endpoint observed background_expected q_BH",
    "07_validation/motif_position/rice/position/by_edge.tsv": "TF target motif_id site_start0 max_bp",
    "07_validation/motif_position/rice/centrality/by_tf.tsv": "group TF q_BH p_upper",
    "07_validation/robustness/rice/grid/by_edge.tsv": "TF target rule p_limit any_bp fixed_bp",
    "08_sample_audit/coverage/rice/flow.tsv": "sample organ step26 paper_minus_author metacells",
    "08_sample_audit/coverage/rice/replicates.tsv": "organ cell_type n_metacells_Rep1 n_metacells_Rep2",
    "08_sample_audit/step58/review/rice/variance.tsv": "regulon status boundary",
    "08_sample_audit/step60/cross/rice/regulons.tsv": "regulon pattern status n_retained n_evaluable",
    "08_sample_audit/step59/review/rice/top10.tsv": "grouping group regulon kept10 rank",
    "08_sample_audit/step59/rss/rice/scores.tsv": "scenario grouping group regulon rank",
    "08_sample_audit/step59/sensitivity/rice/scores.tsv": "scenario grouping group regulon rank",
    "08_sample_audit/step59/composition/rice/composition.tsv": "organ cell_type sample n_mc n_cells",
    "08_sample_audit/step58/fits/samples/rice/fits.tsv": "regulon status method unit",
    "08_sample_audit/step58/pairs/rice/regulons.tsv": "regulon positive_pairs spearman",
}
if len(sys.argv) != 1:
    sys.exit("用法  python3 -I -B 09_candidate_prioritization/v2/step66_review/scripts/check_inputs.py")
issues = []
for path in ["pixi.toml", "pixi.lock", *files]:
    p = Path(path)
    if not p.is_file() or p.stat().st_size == 0:
        issues.append("缺少文件或文件为空 " + path)
    elif p.suffix in (".tsv", ".csv"):
        with p.open(encoding="utf-8", newline="") as f:
            header = next(csv.reader(f, delimiter="\t" if p.suffix == ".tsv" else ","))
        missing = set(files[path].split()) - set(header)
        if missing:
            issues.append(path + " 缺列 " + ", ".join(sorted(missing)))
    elif p.suffix == ".loom":
        with p.open("rb") as f:
            if f.read(8) != b"\x89HDF\r\n\x1a\n":
                issues.append("Loom 格式不符 " + path)

for name in ("rsvg-convert", "pdfunite", "pdftoppm", "pdftotext", "pdffonts", "pdfinfo"):
    if not shutil.which("/usr/bin/"+name):
        issues.append("缺少 /usr/bin/" + name)
for name in ("pixi", "fc-match"):
    if not shutil.which(name):
        issues.append("找不到命令 " + name)
if issues:
    sys.exit("\n".join(issues))
for font in ("Noto Sans CJK SC", "Liberation Sans", "Liberation Mono"):
    actual = subprocess.check_output(["fc-match", "-f", "%{family}", font]).decode().split(",")
    if font not in actual:
        sys.exit("缺少字体 " + font)

# 只验证锁定环境内的包可导入，不求解、不安装。
tests = {
    "base": ["python", "-I", "-B", "-c", "import numpy, pandas"],
    "pyscenic": ["python", "-I", "-B", "-c", "import h5py, numpy, pandas, PIL.Image"],
    "r": ["Rscript", "--vanilla", "-e", 'for (p in c("Matrix","matrixStats","data.table")) loadNamespace(p)'],
}
for env, command in tests.items():
    subprocess.run(["pixi", "run", "--locked", "--no-install", "--offline", "-e", env, *command], check=True)
print("PASS 66 inputs", len(files), "files, three Pixi environments, graphics tools and fonts")
