#!/usr/bin/env bash
#SBATCH --job-name=RStudio_CaseAfterSCENIC
#SBATCH -p Normal
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --cpus-per-task=3
#SBATCH --mem=150G
#SBATCH -o /public/home/liuzhongpeng/rice_singlecell_atlas_v1/workflow_singlecell_v2/logs/rstudio_case_after_scenic.%j.out
#SBATCH -e /public/home/liuzhongpeng/rice_singlecell_atlas_v1/workflow_singlecell_v2/logs/rstudio_case_after_scenic.%j.err

# 新副本：模块15独立R AUCell案例用；不修改/启动原RStudio作业。
# 保留原3 CPU /150G、认证、共享标签状态和no-workspace行为。
# 不依赖11月30日待删除共享路径。日志含未来动态密码，请仅本人读取。
# 此文件从未提交；先确认README里的缺包和GMT来源，再由用户决定是否提交。
# logs目录须预先存在（部署静态核查记录了此目录）；不会自动提交。

set -euo pipefail
umask 077

# 1. 加载 Singularity。
source /public/home/liuzhongpeng/miniconda3/etc/profile.d/conda.sh
conda activate /public/home/liuzhongpeng/miniconda3/envs/singularity

# 2. 使用原镜像、R 环境及用户状态目录。
USER_NAME="$(whoami)"
NODE="$(hostname)"
IMAGE="/public/home/liuzhongpeng/rstudio_hpc/rstudio_4.4.2.sif"
R_ENV="/public/home/liuzhongpeng/.local/share/mamba/envs/singlecell"

# 临时配置每个作业独立；脚本标签状态始终使用原来的共享目录。
PROJECT="/public/home/liuzhongpeng/rice_singlecell_atlas_v1/workflow_singlecell_v2"
WORKDIR="${PROJECT}/_scratch/rstudio_case_after_scenic/${SLURM_JOB_ID}"
RSTUDIO_STATE="/public/home/liuzhongpeng/.local/share/rstudio"
RSTUDIO_CONFIG="/public/home/liuzhongpeng/.config/rstudio"

mkdir -p "${WORKDIR}/tmp" "${RSTUDIO_STATE}" "${RSTUDIO_CONFIG}"
chmod 700 "${WORKDIR}"

export SINGULARITYENV_LC_ALL=C.UTF-8
export SINGULARITYENV_TMPDIR="${WORKDIR}/tmp"
export SINGULARITYENV_OMP_NUM_THREADS=1
export SINGULARITYENV_OPENBLAS_NUM_THREADS=1
export SINGULARITYENV_MKL_NUM_THREADS=1
export SINGULARITYENV_RSTUDIO_DATA_HOME="${RSTUDIO_STATE}"
export SINGULARITYENV_RSTUDIO_CONFIG_HOME="${RSTUDIO_CONFIG}"

echo "[INFO] R version:"
"${R_ENV}/bin/R" --version

# 3. 会话配置：新启动和挂起恢复都跳过旧的全局变量。
#    no 表示默认不保存退出时的工作区；0 是不恢复工作区的参数值。
cat > "${WORKDIR}/rsession.conf" <<'EOF'
r-restore-workspace=0
session-save-action-default=no
EOF

# 4. R 会话使用 singlecell 环境；参数由 rserver 统一传入。
#    不在 wrapper 中重复添加会话参数。
cat > "${WORKDIR}/rsession-wrapper.sh" <<EOF
#!/usr/bin/env bash
export TMPDIR="${WORKDIR}/tmp"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PATH="${R_ENV}/bin:\${PATH}"
export LD_LIBRARY_PATH="${R_ENV}/lib:\${LD_LIBRARY_PATH:-}"
exec /usr/lib/rstudio-server/bin/rsession "\$@"
EOF
chmod 700 "${WORKDIR}/rsession-wrapper.sh"

# 5. 自动选择端口并生成本次登录密码。
PORT=$(python3 - <<'PY'
import socket
with socket.socket() as sock:
    sock.bind(("", 0))
    print(sock.getsockname()[1])
PY
)

PASSWORD=$(openssl rand -base64 18 | tr -d '/+=')
export SINGULARITYENV_PASSWORD="${PASSWORD}"

# 6. 打印连接信息。每次提交后使用本次作业的新节点、端口和密码。
echo
echo "========== RStudio Server =========="
echo "Job ID       : ${SLURM_JOB_ID}"
echo "Compute node : ${NODE}"
echo "CPUs         : ${SLURM_CPUS_PER_TASK}"
echo "R environment: ${R_ENV}"
echo "State        : ${RSTUDIO_STATE}"
echo "Workspace    : skip restoring old variables"
echo "Port         : ${PORT}"
echo "Username     : ${USER_NAME}"
echo "Password     : ${PASSWORD}"
echo
echo "在自己的电脑建立 SSH 隧道："
echo "ssh -N -L 8787:${NODE}:${PORT} ${USER_NAME}@10.33.34.238"
echo "浏览器访问：http://localhost:8787"
echo "停止当前作业：scancel ${SLURM_JOB_ID}"
echo "===================================="
echo

# 7. 新HOME项目可写；输入/参考/资源覆盖为只读，保留正常HOME与包可见性。
BINDS=(--bind "${PROJECT}:${PROJECT}:rw")
for RESOURCE in inputs reference references resources; do
    if [[ -d "${PROJECT}/${RESOURCE}" ]]; then
        BINDS+=(--bind "${PROJECT}/${RESOURCE}:${PROJECT}/${RESOURCE}:ro")
    fi
done
singularity exec \
    --scratch /run,/var/lib/rstudio-server \
    --bind "${R_ENV}:${R_ENV}" \
    "${BINDS[@]}" \
    --bind "${WORKDIR}/rsession-wrapper.sh:/tmp/rsession-wrapper.sh:ro" \
    --bind "${WORKDIR}/rsession.conf:/tmp/rsession-no-workspace.conf:ro" \
    "${IMAGE}" \
    rserver \
        --rsession-config-file=/tmp/rsession-no-workspace.conf \
        --www-address=0.0.0.0 \
        --www-port="${PORT}" \
        --auth-none=0 \
        --auth-pam-helper-path=pam-helper \
        --auth-timeout-minutes=0 \
        --auth-stay-signed-in-days=30 \
        --server-user="${USER_NAME}" \
        --rsession-which-r="${R_ENV}/bin/R" \
        --rsession-path=/tmp/rsession-wrapper.sh \
        --server-daemonize=0

