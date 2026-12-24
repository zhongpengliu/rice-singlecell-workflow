#!/usr/bin/env bash

set -uo pipefail

# ============================================================
# 0. 基本设置
# ============================================================

PROJECT="PRJNA974167"

# 脚本所在目录作为项目根目录
BASE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

OUT="$BASE/sra"
LOG="$BASE/logs"

SRR_LIST="$BASE/SRR_Acc_List.txt"
URL_TABLE="$BASE/SRR_URL.tsv"
FAILED_URL="$BASE/failed_srapath.tsv"

# ------------------------------------------------------------
# 下载并行参数
# ------------------------------------------------------------

# 同时下载多少个 SRR
JOBS=10

# 每个 SRR 使用多少个 HTTP 分片连接
#
# JOBS=10
# CONNECTIONS=4
#
# 理论最大连接数约：
# 10 × 4 = 40
#
# 建议先用 4，不要一开始直接调到 16
CONNECTIONS=4

# aria2 最小分片大小
MIN_SPLIT_SIZE="64M"

# srapath 最大重试次数
RETRY=5


mkdir -p "$OUT" "$LOG"

OUT=$(readlink -f "$OUT")
LOG=$(readlink -f "$LOG")


echo "============================================================"
echo "[INFO] Project      : $PROJECT"
echo "[INFO] Base         : $BASE"
echo "[INFO] Output       : $OUT"
echo "[INFO] SRR jobs     : $JOBS"
echo "[INFO] Connections  : $CONNECTIONS / SRR"
echo "[INFO] Max HTTP conn: $((JOBS * CONNECTIONS))"
echo "============================================================"


# ============================================================
# 1. 检查软件
# ============================================================

echo
echo "[STEP 0] 检查软件..."

for CMD in \
    curl \
    srapath \
    aria2c \
    vdb-validate \
    xargs \
    awk
do
    if ! command -v "$CMD" >/dev/null 2>&1
    then
        echo "[ERROR] 找不到命令: $CMD"
        exit 1
    fi
done

echo "[OK] 所需软件全部存在"


# ============================================================
# 2. 获取 SRR 列表
#
# 如果 SRR_Acc_List.txt 已经存在：
#     直接使用
#
# 不会重新生成
# ============================================================

if [[ -s "$SRR_LIST" ]]
then
    echo
    echo "[STEP 1] 已存在 SRR_Acc_List.txt，直接使用"

else

    echo
    echo "[STEP 1] 获取 PRJNA974167 的 SRR 列表..."

    curl \
        -fsSL \
        --retry 5 \
        --retry-delay 3 \
        "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${PROJECT}&result=read_run&fields=run_accession&format=tsv" \
    | tail -n +2 \
    | sed '/^$/d' \
    | sort -u \
    > "$SRR_LIST"

fi


N_SRR=$(wc -l < "$SRR_LIST")


echo "[INFO] SRR 总数: $N_SRR"


if [[ "$N_SRR" -eq 0 ]]
then
    echo "[ERROR] SRR 列表为空"
    exit 1
fi


# ============================================================
# 3. URL 表
#
# 已经存在：
#
# SRR_URL.tsv
#
# 中的 URL 不重新解析。
#
# 只对缺失的 SRR 使用 srapath。
# ============================================================

touch "$URL_TABLE"

TMP_URL="${URL_TABLE}.tmp.$$"

: > "$TMP_URL"
: > "$FAILED_URL"


echo
echo "[STEP 2] 检查 SRA URL..."


while IFS= read -r SRR
do

    [[ -z "$SRR" ]] && continue


    # --------------------------------------------------------
    # 3.1 已经有 URL
    # --------------------------------------------------------

    EXISTING=$(
        awk -F '\t' \
            -v s="$SRR" \
            '$1==s && $2 ~ /^https?:\/\// {
                print $2
                exit
            }' \
            "$URL_TABLE"
    )


    if [[ "$EXISTING" =~ ^https?:// ]]
    then

        printf "%s\t%s\n" \
            "$SRR" \
            "$EXISTING" \
            >> "$TMP_URL"

        continue
    fi


    # --------------------------------------------------------
    # 3.2 没有 URL → 使用 srapath
    # --------------------------------------------------------

    echo "[RESOLVE] $SRR"

    URL=""


    for ((i=1; i<=RETRY; i++))
    do

        URL=$(
            srapath "$SRR" 2>/dev/null \
            | awk '/^https?:\/\// {
                print
                exit
            }'
        )


        if [[ "$URL" =~ ^https?:// ]]
        then
            echo "[OK] $SRR"
            break
        fi


        echo "[RETRY $i/$RETRY] $SRR"

        sleep 3

    done


    # --------------------------------------------------------
    # 3.3 srapath 失败
    #
    # 尝试 NCBI AWS 公共 SRA 路径
    #
    # 注意：
    # curl 使用 HEAD (-I)
    #
    # 不会把整个几十 GB 文件下载到 /dev/null
    # --------------------------------------------------------

    if [[ ! "$URL" =~ ^https?:// ]]
    then

        AWS_URL="https://sra-pub-run-odp.s3.amazonaws.com/sra/${SRR}/${SRR}"

        echo "[FALLBACK] 测试 AWS: $SRR"


        HTTP_CODE=$(
            curl \
                -L \
                -I \
                -s \
                -o /dev/null \
                -w "%{http_code}" \
                --connect-timeout 15 \
                --max-time 30 \
                "$AWS_URL" \
                || true
        )


        if [[ "$HTTP_CODE" == "200" ]]
        then

            URL="$AWS_URL"

            echo "[AWS OK] $SRR"

        else

            echo "[WARNING] 无法解析 URL: $SRR"

            printf "%s\n" \
                "$SRR" \
                >> "$FAILED_URL"

            continue

        fi

    fi


    printf "%s\t%s\n" \
        "$SRR" \
        "$URL" \
        >> "$TMP_URL"


done < "$SRR_LIST"


# ------------------------------------------------------------
# 新 URL 表替换旧表
# ------------------------------------------------------------

mv "$TMP_URL" "$URL_TABLE"


N_URL=$(wc -l < "$URL_TABLE")


echo
echo "============================================================"
echo "SRR 总数 : $N_SRR"
echo "URL 数量 : $N_URL"
echo "============================================================"


if [[ "$N_URL" -lt "$N_SRR" ]]
then

    echo
    echo "[WARNING] 有部分 SRR 暂时无法获得 URL"
    echo "[WARNING] 失败列表：$FAILED_URL"
    echo "[WARNING] 其余 SRR 继续下载"

fi


# ============================================================
# 4. 下载逻辑
#
# 情况 A：
#
#   SRR.sra 已存在
#       ↓
#   vdb-validate
#       ↓
#   完整
#       ↓
#   SKIP
#
#
# 情况 B：
#
#   SRR.sra 已存在
#       ↓
#   vdb-validate 失败
#       ↓
#   aria2c --continue=true
#       ↓
#   继续下载
#
#
# 情况 C：
#
#   SRR.sra 不存在
#       ↓
#   aria2c 正常下载
#
# ============================================================

echo
echo "============================================================"
echo "[STEP 3] 开始 / 继续 SRA 下载"
echo "============================================================"

echo "[INFO] 同时下载 SRR : $JOBS"
echo "[INFO] 每个 SRR 连接: $CONNECTIONS"
echo "[INFO] 理论最大连接数: $((JOBS * CONNECTIONS))"


export OUT
export LOG
export CONNECTIONS
export MIN_SPLIT_SIZE


xargs \
    -P "$JOBS" \
    -n 2 \
    bash -c '

set -uo pipefail


SRR="$1"
URL="$2"


DIR="${OUT}/${SRR}"

FILE="${DIR}/${SRR}.sra"

COMPLETE="${DIR}/.download_complete"

DOWNLOAD_LOG="${LOG}/${SRR}.aria2.log"

VALIDATE_LOG="${LOG}/${SRR}.validate.log"


mkdir -p "$DIR"


echo
echo "============================================================"
echo "[CHECK] $SRR"
echo "[FILE]  $FILE"
echo "============================================================"


# ============================================================
# A. 已经有 complete 标记
#
# 并且标记比 SRA 文件新
#
# → 说明以前已经通过 vdb-validate
# → 直接跳过
# ============================================================

if [[ -s "$FILE" ]] \
   && [[ -f "$COMPLETE" ]] \
   && [[ "$COMPLETE" -nt "$FILE" ]]
then

    SIZE=$(du -h "$FILE" | cut -f1)

    echo "[SKIP] $SRR 已验证完成 ($SIZE)"

    exit 0

fi


# ============================================================
# B. 已经存在 SRA 文件
#
# 先进行完整性检查
# ============================================================

if [[ -s "$FILE" ]]
then

    SIZE=$(du -h "$FILE" | cut -f1)

    echo "[EXIST] $SRR 已存在文件: $SIZE"
    echo "[VALIDATE] 检查是否已经完整..."


    if vdb-validate "$FILE" \
        > "$VALIDATE_LOG" \
        2>&1
    then

        touch "$COMPLETE"

        rm -f "${FILE}.aria2"

        echo "[VALIDATE OK] $SRR"
        echo "[SKIP] 不重新下载"

        exit 0

    else

        echo "[INCOMPLETE] $SRR"
        echo "[RESUME] 从已有文件继续下载"

    fi

else

    echo "[NEW] $SRR 尚未开始下载"

fi


# ============================================================
# C. aria2c 下载 / 断点续传
#
# --continue=true
#     继续已有文件
#
# --always-resume=true
#     如果服务器不能续传：
#     直接失败
#     不允许偷偷从头覆盖现有文件
#
# -x CONNECTIONS
#     每服务器最大连接数
#
# -s CONNECTIONS
#     单文件分片数量
#
# --file-allocation=none
#     不预先分配几十 GB 文件
# ============================================================

echo "[DOWNLOAD] $SRR"
echo "[URL] $URL"


aria2c \
    --continue=true \
    --always-resume=true \
    --auto-file-renaming=false \
    --allow-overwrite=false \
    --file-allocation=none \
    --max-tries=0 \
    --retry-wait=5 \
    --connect-timeout=30 \
    --timeout=60 \
    --max-connection-per-server="$CONNECTIONS" \
    --split="$CONNECTIONS" \
    --min-split-size="$MIN_SPLIT_SIZE" \
    --summary-interval=30 \
    --console-log-level=notice \
    --dir="$DIR" \
    --out="${SRR}.sra" \
    "$URL" \
    > "$DOWNLOAD_LOG" \
    2>&1


STATUS=$?


# ============================================================
# D. aria2c 返回失败
# ============================================================

if [[ "$STATUS" -ne 0 ]]
then

    SIZE="0"

    if [[ -f "$FILE" ]]
    then
        SIZE=$(du -h "$FILE" | cut -f1)
    fi


    echo "[DOWNLOAD FAILED] $SRR"
    echo "[CURRENT SIZE] $SIZE"
    echo "[LOG] $DOWNLOAD_LOG"

    exit 0

fi


# ============================================================
# E. 下载结束
#
# 再运行 vdb-validate
# ============================================================

SIZE=$(du -h "$FILE" | cut -f1)

echo "[DOWNLOAD FINISHED] $SRR  $SIZE"

echo "[VALIDATE] $SRR"


if vdb-validate "$FILE" \
    > "$VALIDATE_LOG" \
    2>&1
then

    touch "$COMPLETE"

    rm -f "${FILE}.aria2"

    echo "[VALIDATE OK] $SRR"
    echo "[COMPLETE] $SRR"

else

    rm -f "$COMPLETE"

    echo "[VALIDATE FAILED] $SRR"
    echo "[KEEP FILE] 保留已有文件，下一次继续下载"
    echo "[LOG] $VALIDATE_LOG"

fi


' _ < "$URL_TABLE"


# ============================================================
# 5. 最终统计
# ============================================================

echo
echo "============================================================"
echo "[STEP 4] 当前下载情况"
echo "============================================================"


N_FILE=$(
    find "$OUT" \
        -mindepth 2 \
        -maxdepth 2 \
        -type f \
        -name "SRR*.sra" \
    | wc -l
)


N_COMPLETE=$(
    find "$OUT" \
        -mindepth 2 \
        -maxdepth 2 \
        -type f \
        -name ".download_complete" \
    | wc -l
)


N_ARIA2=$(
    find "$OUT" \
        -mindepth 2 \
        -maxdepth 2 \
        -type f \
        -name "*.aria2" \
    | wc -l
)


echo
echo "SRR 总数           : $N_SRR"
echo "URL 数量           : $N_URL"
echo "已有 SRA 文件      : $N_FILE"
echo "已验证完整         : $N_COMPLETE"
echo "aria2 未完成任务   : $N_ARIA2"


echo
echo "当前磁盘占用："

du -sh "$OUT"


echo
echo "============================================================"
echo "[DONE]"
echo "============================================================"
