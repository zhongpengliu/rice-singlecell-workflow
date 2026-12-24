#!/usr/bin/env bash
# ============================================================
# Step 12：安装 CellBender 独立 CPU 环境（辅助脚本）
# ============================================================

set -euo pipefail

# CellBender 独立 CPU 环境，避免影响现有 singlecell 环境。
ENV_NAME="cellbender-cpu"
PYTHON_VERSION="3.12"
CELLBENDER_VERSION="0.4.0"

eval "$(micromamba shell hook --shell bash)"

echo "创建环境：${ENV_NAME}"
micromamba create \
  --yes \
  --name "${ENV_NAME}" \
  --channel conda-forge \
  "python=${PYTHON_VERSION}" \
  pip \
  pytables

micromamba activate "${ENV_NAME}"

echo "安装 CPU 版 PyTorch"
python -m pip install --upgrade pip setuptools wheel
python -m pip install \
  --index-url https://download.pytorch.org/whl/cpu \
  torch

echo "安装 CellBender ${CELLBENDER_VERSION}"
python -m pip install "cellbender==${CELLBENDER_VERSION}"

echo "检查依赖和安装结果"
python -m pip check
cellbender --version
python - <<'PY'
import torch

print("PyTorch:", torch.__version__)
print("CUDA available:", torch.cuda.is_available())
print("PyTorch CPU threads:", torch.get_num_threads())
PY

echo
echo "安装完成。以后使用前运行：micromamba activate ${ENV_NAME}"
