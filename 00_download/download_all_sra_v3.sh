#!/usr/bin/env bash

set -uo pipefail


# ============================================================
# 0. 基本参数
# ============================================================

BASE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

OUT="$BASE/sra"
LOG="$BASE/logs"

URL_TABLE="$BASE/SRR_URL.tsv"

# 第一阶段：同时下载多少个 SRR
DOWNLOAD_JOBS=129

# 每个 SRR 使用多少个 HTTP 连接
CONNECTIONS=4

# vdb-validate 同时检查多少个
VALIDATE_JOBS=129


mkdir -p "$OUT" "$LOG"

OUT=$(readlink -f "$OUT")
LOG=$(readlink -f "$LOG")


# 临时文件
MISSING_QUEUE="$BASE/missing_download.tsv"

FAILED_LIST="$BASE/validate_failed.txt"
FAILED_QUEUE="$BASE/failed_resume.tsv"

REDOWNLOAD_LIST="$BASE/redownload_required.txt"

VAL1_DIR="$BASE/.validate_round1"
VAL2_DIR="$BASE/.validate_round2"


echo "============================================================"
echo "[INFO] Base              : $BASE"
echo "[INFO] SRA               : $OUT"
echo "[INFO] 下载并行          : $DOWNLOAD_JOBS"
echo "[INFO] 每个文件连接数    : $CONNECTIONS"
echo "[INFO] Validate 并行     : $VALIDATE_JOBS"
echo "============================================================"


# ============================================================
# 1. 检查软件
# ============================================================

echo
echo "[STEP 0] 检查软件"


for CMD in aria2c vdb-validate
do

    if ! command -v "$CMD" >/dev/null 2>&1
    then
        echo "[ERROR] 找不到命令: $CMD"
        exit 1
    fi

done


if [[ ! -s "$URL_TABLE" ]]
then
    echo "[ERROR] 找不到 URL 表：$URL_TABLE"
    exit 1
fi


echo "[OK] 软件检查完成"


# ============================================================
# 2. 第一阶段
#
# 只寻找“完全没有 .sra”的 SRR
#
# 注意：
# 已经存在的文件：
#
#   3G
#   2G
#   45M
#   1M
#
# 全部先跳过。
#
# 不做 vdb-validate。
# ============================================================

echo
echo "============================================================"
echo "[STEP 1] 查找还没有下载的 SRR"
echo "============================================================"


: > "$MISSING_QUEUE"


while IFS=$'\t' read -r SRR URL REST
do

    [[ -z "$SRR" ]] && continue
    [[ -z "$URL" ]] && continue

    DIR="$OUT/$SRR"
    FILE="$DIR/$SRR.sra"

    mkdir -p "$DIR"


    # --------------------------------------------------------
    # 文件已经存在
    #
    # 不管大小
    # 第一阶段全部跳过
    # --------------------------------------------------------

    if [[ -s "$FILE" ]]
    then

        SIZE=$(du -h "$FILE" | cut -f1)

        echo "[EXIST] $SRR  $SIZE"

        continue
    fi


    # --------------------------------------------------------
    # 文件不存在
    # 加入第一轮下载队列
    # --------------------------------------------------------

    printf "%s\t%s\n" \
        "$SRR" \
        "$URL" \
        >> "$MISSING_QUEUE"


    echo "[MISSING] $SRR"


done < "$URL_TABLE"


N_MISSING=$(wc -l < "$MISSING_QUEUE")


echo
echo "============================================================"
echo "需要新下载的 SRR：$N_MISSING"
echo "============================================================"


# ============================================================
# 3. 下载所有不存在的 SRR
#
# 10 个 SRR 同时下载
#
# 每个 SRR 最多 4 个连接
# ============================================================

echo
echo "============================================================"
echo "[STEP 2] 下载所有不存在的 SRR"
echo "============================================================"

echo "[INFO] SRR 并行      : $DOWNLOAD_JOBS"
echo "[INFO] 单文件连接    : $CONNECTIONS"
echo "[INFO] 最大连接理论值: $((DOWNLOAD_JOBS * CONNECTIONS))"


export OUT
export LOG
export CONNECTIONS


if [[ "$N_MISSING" -gt 0 ]]
then


xargs \
    -P "$DOWNLOAD_JOBS" \
    -n 2 \
    bash -c '

SRR="$1"
URL="$2"

DIR="${OUT}/${SRR}"
FILE="${DIR}/${SRR}.sra"

LOGFILE="${LOG}/${SRR}.aria2.log"

mkdir -p "$DIR"


echo
echo "============================================================"
echo "[START] $SRR"
echo "============================================================"


aria2c \
    --continue=true \
    --always-resume=true \
    --auto-file-renaming=false \
    --file-allocation=none \
    --max-tries=0 \
    --retry-wait=5 \
    --connect-timeout=30 \
    --timeout=60 \
    --max-connection-per-server="$CONNECTIONS" \
    --split="$CONNECTIONS" \
    --min-split-size=64M \
    --summary-interval=30 \
    --dir="$DIR" \
    --out="${SRR}.sra" \
    "$URL" \
    > "$LOGFILE" \
    2>&1


STATUS=$?


if [[ "$STATUS" -eq 0 ]]
then

    SIZE=$(du -h "$FILE" | cut -f1)

    echo "[DOWNLOAD OK] $SRR  $SIZE"

else

    echo "[DOWNLOAD FAILED] $SRR"
    echo "[KEEP] 已下载部分保留"

fi


' _ < "$MISSING_QUEUE"


else

    echo "[INFO] 没有新的 SRR 需要下载"

fi


# ============================================================
# 4. 所有第一轮下载结束
#
# 现在才开始 vdb-validate
#
# 20 个同时检查
# ============================================================

echo
echo "============================================================"
echo "[STEP 3] 第一轮完整性检查"
echo "[INFO] 20 个并行 vdb-validate"
echo "============================================================"


rm -rf "$VAL1_DIR"
mkdir -p "$VAL1_DIR"

: > "$FAILED_LIST"


export VAL1_DIR


find "$OUT" \
    -mindepth 2 \
    -maxdepth 2 \
    -type f \
    -name "SRR*.sra" \
    -print0 \
| xargs \
    -0 \
    -r \
    -P "$VALIDATE_JOBS" \
    -n 1 \
    bash -c '

FILE="$1"

DIR=$(dirname "$FILE")
SRR=$(basename "$FILE" .sra)

LOGFILE="${LOG}/${SRR}.validate1.log"


echo "[VALIDATE] $SRR"


if vdb-validate "$FILE" \
    > "$LOGFILE" \
    2>&1
then

    echo "OK" \
        > "${VAL1_DIR}/${SRR}.status"

    echo "[OK] $SRR"

else

    echo "FAILED" \
        > "${VAL1_DIR}/${SRR}.status"

    echo "[FAILED] $SRR"

fi


' _


# ============================================================
# 5. 收集第一轮验证失败的 SRR
# ============================================================

shopt -s nullglob


for STATUS_FILE in "$VAL1_DIR"/*.status
do

    STATUS=$(cat "$STATUS_FILE")

    if [[ "$STATUS" == "FAILED" ]]
    then

        SRR=$(basename "$STATUS_FILE" .status)

        echo "$SRR" >> "$FAILED_LIST"

    fi

done


shopt -u nullglob


N_FAILED=$(wc -l < "$FAILED_LIST")


echo
echo "============================================================"
echo "第一轮验证失败：$N_FAILED"
echo "============================================================"


# ============================================================
# 6. 如果全部完整
#
# 直接结束
# ============================================================

if [[ "$N_FAILED" -eq 0 ]]
then

    echo
    echo "============================================================"
    echo "[SUCCESS] 所有 SRA 文件全部完整"
    echo "============================================================"

    du -sh "$OUT"

    exit 0
fi


# ============================================================
# 7. 建立失败文件续传队列
# ============================================================

: > "$FAILED_QUEUE"


awk -F '\t' '
    NR==FNR {
        bad[$1]=1
        next
    }

    ($1 in bad) {
        print $1 "\t" $2
    }
' \
"$FAILED_LIST" \
"$URL_TABLE" \
> "$FAILED_QUEUE"


echo
echo "============================================================"
echo "[STEP 4] 对验证失败的文件进行 aria2c 续传"
echo "============================================================"


# ============================================================
# 8. FAILED 文件
#
# 不删除！
#
# aria2c -c 接着已有文件继续
#
# 比如：
#
# 45M / 3G
#
# → 从已有部分继续
# ============================================================

xargs \
    -P "$DOWNLOAD_JOBS" \
    -n 2 \
    bash -c '

SRR="$1"
URL="$2"

DIR="${OUT}/${SRR}"
FILE="${DIR}/${SRR}.sra"

LOGFILE="${LOG}/${SRR}.resume.log"


if [[ -s "$FILE" ]]
then

    SIZE=$(du -h "$FILE" | cut -f1)

    echo
    echo "[RESUME] $SRR"
    echo "[CURRENT SIZE] $SIZE"

else

    echo
    echo "[RETRY] $SRR 文件不存在"

fi


aria2c \
    --continue=true \
    --always-resume=true \
    --auto-file-renaming=false \
    --file-allocation=none \
    --max-tries=0 \
    --retry-wait=5 \
    --connect-timeout=30 \
    --timeout=60 \
    --max-connection-per-server="$CONNECTIONS" \
    --split="$CONNECTIONS" \
    --min-split-size=64M \
    --summary-interval=30 \
    --dir="$DIR" \
    --out="${SRR}.sra" \
    "$URL" \
    > "$LOGFILE" \
    2>&1


if [[ $? -eq 0 ]]
then

    SIZE=$(du -h "$FILE" | cut -f1)

    echo "[RESUME OK] $SRR  $SIZE"

else

    echo "[RESUME FAILED] $SRR"

fi


' _ < "$FAILED_QUEUE"


# ============================================================
# 9. 第二次验证
#
# 只检查刚才失败过的 SRR
# ============================================================

echo
echo "============================================================"
echo "[STEP 5] 第二轮完整性检查"
echo "============================================================"


rm -rf "$VAL2_DIR"
mkdir -p "$VAL2_DIR"

: > "$REDOWNLOAD_LIST"

export VAL2_DIR


cut -f1 "$FAILED_QUEUE" \
| xargs \
    -r \
    -P "$VALIDATE_JOBS" \
    -n 1 \
    bash -c '

SRR="$1"

FILE="${OUT}/${SRR}/${SRR}.sra"

LOGFILE="${LOG}/${SRR}.validate2.log"


echo "[REVALIDATE] $SRR"


if vdb-validate "$FILE" \
    > "$LOGFILE" \
    2>&1
then

    echo "OK" \
        > "${VAL2_DIR}/${SRR}.status"

    echo "[OK] $SRR"

else

    echo "FAILED" \
        > "${VAL2_DIR}/${SRR}.status"

    echo "[STILL FAILED] $SRR"

fi


' _


# ============================================================
# 10. 找出真正可能需要从头重新下载的 SRR
# ============================================================

shopt -s nullglob


for STATUS_FILE in "$VAL2_DIR"/*.status
do

    STATUS=$(cat "$STATUS_FILE")

    if [[ "$STATUS" == "FAILED" ]]
    then

        SRR=$(basename "$STATUS_FILE" .status)

        echo "$SRR" >> "$REDOWNLOAD_LIST"

    fi

done


shopt -u nullglob


N_REDOWLOAD=$(wc -l < "$REDOWNLOAD_LIST")


# ============================================================
# 11. 最终统计
# ============================================================

TOTAL=$(
    find "$OUT" \
        -mindepth 2 \
        -maxdepth 2 \
        -type f \
        -name "*.sra" \
    | wc -l
)


echo
echo "============================================================"
echo "[FINAL]"
echo "============================================================"

echo "当前 SRA 文件数量     : $TOTAL"
echo "第一轮验证失败        : $N_FAILED"
echo "续传后仍然失败        : $N_REDOWLOAD"

echo


if [[ "$N_REDOWLOAD" -eq 0 ]]
then

    echo "[SUCCESS] 所有 SRA 最终验证通过"

else

    echo "[WARNING] 以下 SRR 续传后仍然失败："

    cat "$REDOWNLOAD_LIST"

    echo
    echo "这些文件才可能需要删除后从头重新下载。"
    echo "列表：$REDOWNLOAD_LIST"

fi


echo
echo "当前占用空间："

du -sh "$OUT"


echo
echo "============================================================"
echo "[DONE]"
echo "============================================================"
