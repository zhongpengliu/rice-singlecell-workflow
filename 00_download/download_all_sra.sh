#!/usr/bin/env bash

set -uo pipefail

# ============================================================
# 0. 基本设置
# ============================================================

PROJECT="PRJNA974167"

BASE="$PWD"
OUT="$BASE/sra"
LOG="$BASE/logs"

SRR_LIST="$BASE/SRR_Acc_List.txt"
URL_TABLE="$BASE/SRR_URL.tsv"
FAILED_URL="$BASE/failed_srapath.tsv"

# 同时下载 4 个 SRR
JOBS=10

# srapath 最大重试次数
RETRY=5

mkdir -p "$OUT" "$LOG"

# 解析软链接后的真实存储位置
OUT=$(readlink -f "$OUT")

echo "============================================================"
echo "[INFO] Project : $PROJECT"
echo "[INFO] Base    : $BASE"
echo "[INFO] Output  : $OUT"
echo "[INFO] Jobs    : $JOBS"
echo "============================================================"


# ============================================================
# 1. 检查软件
# ============================================================

for CMD in curl srapath wget
do
    if ! command -v "$CMD" >/dev/null 2>&1
    then
        echo "[ERROR] 找不到命令: $CMD"
        exit 1
    fi
done


# ============================================================
# 2. SRR列表
#
# 如果已经存在，就直接使用
# 不存在才重新下载
# ============================================================

if [[ -s "$SRR_LIST" ]]
then
    echo
    echo "[STEP 1] 已存在 SRR_Acc_List.txt，直接使用"

else
    echo
    echo "[STEP 1] SRR_Acc_List.txt 不存在，重新获取..."

    curl -fsSL \
    "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${PROJECT}&result=read_run&fields=run_accession&format=tsv" \
    | tail -n +2 \
    | sed '/^$/d' \
    | sort -u \
    > "$SRR_LIST"
fi

N_SRR=$(wc -l < "$SRR_LIST")

echo "[INFO] SRR 数量: $N_SRR"

if [[ "$N_SRR" -eq 0 ]]
then
    echo "[ERROR] SRR列表为空"
    exit 1
fi


# ============================================================
# 3. URL表
#
# 已经解析成功的 SRR 不重新运行 srapath
# 只解析缺失的 SRR
# ============================================================

touch "$URL_TABLE"

TMP_URL="$BASE/SRR_URL.tmp.tsv"
: > "$TMP_URL"
: > "$FAILED_URL"

echo
echo "[STEP 2] 检查缺失的 SRA URL..."


while read -r SRR
do
    [[ -z "$SRR" ]] && continue

    # --------------------------------------------------------
    # 已经存在URL → 直接保留
    # --------------------------------------------------------

    EXISTING=$(awk -v s="$SRR" '$1==s {print $2; exit}' "$URL_TABLE")

    if [[ "$EXISTING" =~ ^https?:// ]]
    then
        printf "%s\t%s\n" "$SRR" "$EXISTING" >> "$TMP_URL"
        continue
    fi


    # --------------------------------------------------------
    # URL不存在 → srapath重试
    # --------------------------------------------------------

    echo "[RESOLVE] $SRR"

    URL=""

    for ((i=1; i<=RETRY; i++))
    do
        URL=$(srapath "$SRR" 2>/dev/null || true)

        if [[ "$URL" =~ ^https?:// ]]
        then
            echo "[OK] $SRR"
            break
        fi

        echo "[RETRY $i/$RETRY] $SRR"

        sleep 3
    done


    # --------------------------------------------------------
    # srapath连续失败：
    # 尝试NCBI AWS标准公开路径
    # --------------------------------------------------------

    if [[ ! "$URL" =~ ^https?:// ]]
    then

        AWS_URL="https://sra-pub-run-odp.s3.amazonaws.com/sra/${SRR}/${SRR}"

        echo "[FALLBACK] 测试 AWS: $SRR"

        HTTP_CODE=$(
            curl \
                -L \
                -s \
                -o /dev/null \
                -w "%{http_code}" \
                --connect-timeout 15 \
                "$AWS_URL"
        )

        if [[ "$HTTP_CODE" == "200" ]]
        then
            URL="$AWS_URL"

            echo "[AWS OK] $SRR"

        else
            echo "[WARNING] 无法解析 $SRR"

            printf "%s\n" "$SRR" >> "$FAILED_URL"

            continue
        fi
    fi


    printf "%s\t%s\n" \
        "$SRR" \
        "$URL" \
        >> "$TMP_URL"

done < "$SRR_LIST"


# 用新表替换旧表
mv "$TMP_URL" "$URL_TABLE"


N_URL=$(wc -l < "$URL_TABLE")

echo
echo "============================================================"
echo "SRR 总数 : $N_SRR"
echo "URL 数量 : $N_URL"
echo "============================================================"


# ============================================================
# 4. 如果URL有缺失，不退出
#
# 有多少下载多少
# ============================================================

if [[ "$N_URL" -lt "$N_SRR" ]]
then
    echo
    echo "[WARNING] 有部分 SRR 暂时无法获得URL"
    echo "[WARNING] 失败列表：$FAILED_URL"
    echo "[WARNING] 其余 SRR 继续下载"
fi


# ============================================================
# 5. 并行下载
#
# wget -c：
#   已下载完成 → 不重新下载
#   部分下载   → 断点续传
#   未下载     → 从头下载
# ============================================================

echo
echo "[STEP 3] 开始/继续下载..."
echo "[INFO] 并行数: $JOBS"

export OUT LOG

xargs -P "$JOBS" -n 2 bash -c '

    SRR="$1"
    URL="$2"

    DIR="${OUT}/${SRR}"
    FILE="${DIR}/${SRR}.sra"
    LOGFILE="${LOG}/${SRR}.wget.log"

    mkdir -p "$DIR"

    echo
    echo "============================================================"
    echo "[START] $SRR"
    echo "[FILE]  $FILE"
    echo "============================================================"

    wget \
        -c \
        --tries=0 \
        --timeout=60 \
        --retry-connrefused \
        -O "$FILE" \
        "$URL" \
        > "$LOGFILE" 2>&1

    STATUS=$?

    if [[ "$STATUS" -eq 0 ]]
    then
        SIZE=$(du -h "$FILE" | cut -f1)
        echo "[OK] $SRR  $SIZE"
    else
        echo "[FAILED] $SRR"
    fi

' _ < "$URL_TABLE"


# ============================================================
# 6. 最终统计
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

echo "SRR总数      : $N_SRR"
echo "URL数量      : $N_URL"
echo "SRA文件数量  : $N_FILE"

echo
echo "当前占用空间："
du -sh "$OUT"

echo
echo "============================================================"
echo "[DONE]"
echo "============================================================"

