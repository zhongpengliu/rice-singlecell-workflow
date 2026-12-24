#!/usr/bin/env bash
set -euo pipefail

# 功能：创建本次 SCENIC 复现的目录结构。
# 输入：无。代码包应已经上传到下面的新目录。
# 输出：原始输入、参考整理、metacell、结果、工具和日志目录。
# 这一步只建立目录；计算步骤按 README 的编号分别运行。

SCENIC="/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce"

mkdir -p "${SCENIC}/reference/CISBP_3.10_rice/original"
mkdir -p "${SCENIC}/reference/PlantTFDB_v5_rice/original"
mkdir -p "${SCENIC}/reference/MSU7_motif_inputs/04_MSU7_ID_mapping"
mkdir -p "${SCENIC}/reference/Combined_CISBP310_PlantTFDBv5_rice"
mkdir -p "${SCENIC}/input_metacells"
mkdir -p "${SCENIC}/results_metacells"
mkdir -p "${SCENIC}/logs"
mkdir -p "${SCENIC}/tools"

echo "新工作目录：${SCENIC}"
echo "下一步：bash ${SCENIC}/00_copy_original_inputs.sh"
