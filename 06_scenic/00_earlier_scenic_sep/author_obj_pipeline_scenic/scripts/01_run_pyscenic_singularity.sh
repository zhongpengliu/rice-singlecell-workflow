#!/usr/bin/env bash
set -euo pipefail

# 宿主机路径
SCENIC="/public/home/liuzhongpeng/rice_singlecell_atlas/scenic"
IMAGE="/public/home/liuzhongpeng/sif/aertslab-pyscenic-0.12.1.sif"
mkdir -p "${SCENIC}/results_metacells"

# 容器内路径：整个 scenic 目录挂载到 /scenic
f_loom_grn="/scenic/input_metacells/00-2.mc_mat_for_step1.loom"
f_tfs="/scenic/reference/Rice_plantTFDB_TF_list.txt"
f_db="/scenic/reference/Rice_gene_tss_updown3k.genes_vs_motifs.rankings.feather"
f_motif="/scenic/reference/rice_plantTFDB_motif.tbl"

grn_output="/scenic/results_metacells/01-step1_adj.tsv"
# 与先前默认剪枝得到的 01-step2_reg.tsv 分开保存，方便比较。
ctx_output="/scenic/results_metacells/01-step2_reg_no_pruning.tsv"
gmt_output="/scenic/results_metacells/01-step2_reg_no_pruning.gmt"
# no_pruning 得到的 regulon 很多。写入 loom 时会把所有 regulon
# 编码为一个复杂的 HDF5 列属性，可能触发“object header message is too large”。
# 输出 CSV 可完整保存“metacell × regulon”的 AUCell 分数，并避开该限制。
auc_output="/scenic/results_metacells/01-step3_aucell_no_pruning.csv"

# 1. GRNBoost2：仅利用表达矩阵和 TF 名单推断候选 TF—基因关系，不使用 motif。
# 已有结果：1,862 个候选 TF 中，1,668 个出现在邻接表；
# 269 个有 motif 注释的 TF 中，264 个出现在邻接表。
# 因此 264 → 17 的数量变化发生在后续 ctx，而不是这一步。
# 已有邻接表时跳过昂贵的 GRN 计算。
if [[ ! -s "${SCENIC}/results_metacells/01-step1_adj.tsv" ]]; then
  time singularity exec --bind "${SCENIC}:/scenic" "${IMAGE}" \
    pyscenic grn \
    "${f_loom_grn}" "${f_tfs}" \
    --method grnboost2 \
    --seed 777 \
    --num_workers 10 \
    --output "${grn_output}"
else
  echo "已有 GRN 邻接表，跳过：${grn_output}"
fi

# 2. ctx：检验 motif 富集。--no_pruning 仍检验富集，
# 但不要求富集的 motif 必须在注释表中对应当前 TF。
if [[ ! -s "${SCENIC}/results_metacells/01-step2_reg_no_pruning.tsv" ]]; then
  time singularity exec --bind "${SCENIC}:/scenic" "${IMAGE}" \
    pyscenic ctx \
    "${grn_output}" "${f_db}" \
    --annotations_fname "${f_motif}" \
    --expression_mtx_fname "${f_loom_grn}" \
    --num_workers 10 \
    --no_pruning \
    --mode "dask_multiprocessing" \
    --output "${ctx_output}"
else
  echo "已有 no_pruning ctx 结果，跳过：${ctx_output}"
fi

# 3. 将 ctx 的结果转换为 GMT，无需再次运行 ctx。
if [[ ! -s "${SCENIC}/results_metacells/01-step2_reg_no_pruning.gmt" ]]; then
  singularity exec --bind "${SCENIC}:/scenic" "${IMAGE}" \
    python -c '
import sys
from pyscenic.cli.utils import load_signatures
from ctxcore.genesig import GeneSignature

regulons = load_signatures(sys.argv[1])
GeneSignature.to_gmt(sys.argv[2], regulons)
print("regulon 数量：", len(regulons))
' "${ctx_output}" "${gmt_output}"
else
  echo "已有 GMT，跳过：${gmt_output}"
fi

# 4. AUCell：为每个 metacell 的每个 regulon 计算活性分数。
if [[ ! -s "${SCENIC}/results_metacells/01-step3_aucell_no_pruning.csv" ]]; then
  time singularity exec --bind "${SCENIC}:/scenic" "${IMAGE}" \
    pyscenic aucell \
    "${f_loom_grn}" "${ctx_output}" \
    --num_workers 10 \
    --seed 777 \
    --output "${auc_output}"
else
  echo "已有 AUCell CSV，跳过：${auc_output}"
fi

echo "完成：${ctx_output}"
echo "GMT：${gmt_output}"
echo "AUCell：${auc_output}"
