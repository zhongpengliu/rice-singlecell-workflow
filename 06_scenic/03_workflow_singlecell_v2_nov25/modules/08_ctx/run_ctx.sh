#!/usr/bin/env bash
# 与案例01_run_pyscenic_singularity.sh的“2. cisTarget”逐段对照。
# 已在workflow.py启动的现有pySCENIC容器内；这里不要再嵌套启动容器。
# 唯一调用者为同目录run_ctx.py；本脚本既不提交作业，也不串联07/09。
set -euo pipefail

if [[ ${SCENIC_STAGE:-} != 1 || ${SCENIC_CTX_CONFIGURED:-} != 1 || $# -ne 17 ]]; then
    echo "请通过workflow.py的08单步事务运行；本脚本需要配置适配器传入17个值。" >&2
    exit 64
fi

## inputs
f_loom_grn=$1
grn_output=$2

## outputs
ctx_output=$3

## reference
# 物种/参考替代：RiceCombined与rice motif注释，不使用hg38/HGNC资源。
f_motif_path=$4
f_db=$5

## 参数：均由run_ctx.py从当前config传入，没有另设默认值。
num_workers=$6
rank_threshold=$7
auc_threshold=$8
nes_threshold=$9
min_orthologous_identity=${10}
max_similarity_fdr=${11}
min_genes=${12}
read -r -a thresholds <<< "${13}"
read -r -a top_n_targets <<< "${14}"
read -r -a top_n_regulators <<< "${15}"

optional_args=()
if [[ ${16} == True ]]; then
    optional_args+=(--mask_dropouts)
fi
if [[ ${17} == True ]]; then
    optional_args+=(--all_modules)
fi

#### 2. cisTarget
# 与案例相同的主命令；保留本工程mode/worker/所有阈值，不声称案例默认最优。
# 任意非零退出码由set -e与Python check=True传回事务，不发布_SUCCESS。
time pyscenic ctx \
    "$grn_output" \
    "$f_db" \
    --annotations_fname "$f_motif_path" \
    --expression_mtx_fname "$f_loom_grn" \
    --mode dask_multiprocessing \
    --num_workers "$num_workers" \
    --output "$ctx_output" \
    --rank_threshold "$rank_threshold" \
    --auc_threshold "$auc_threshold" \
    --nes_threshold "$nes_threshold" \
    --min_orthologous_identity "$min_orthologous_identity" \
    --max_similarity_fdr "$max_similarity_fdr" \
    --thresholds "${thresholds[@]}" \
    --top_n_targets "${top_n_targets[@]}" \
    --top_n_regulators "${top_n_regulators[@]}" \
    --min_genes "$min_genes" \
    ${optional_args[@]+"${optional_args[@]}"}
