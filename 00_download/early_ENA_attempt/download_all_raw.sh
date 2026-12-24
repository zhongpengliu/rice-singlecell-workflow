#!/usr/bin/env bash

set -uo pipefail

# ============================================================
# 基础目录
# ============================================================

BASE="/public/home/liuzhongpeng/rice_singlecell_atlas/raw_data"

META="${BASE}/metadata/ENA_RunTable.tsv"
FASTQ="${BASE}/fastq"
LOG="${BASE}/logs"

mkdir -p "$FASTQ" "$LOG"

DOWNLOAD_LOG="${LOG}/download_fastq.log"
FAILED_LOG="${LOG}/failed_fastq.tsv"

# 清空本次失败记录
: > "$FAILED_LOG"


# ============================================================
# 检查 ENA metadata
# ============================================================

if [ ! -s "$META" ]; then
    echo "[ERROR] 找不到 ENA metadata:"
    echo "$META"
    exit 1
fi


# ============================================================
# 自动识别列
# ============================================================

HEADER=$(head -n 1 "$META")

RUN_COL=$(echo "$HEADER" | awk -F'\t' '
{
    for(i=1;i<=NF;i++)
        if($i=="run_accession") print i
}')

FTP_COL=$(echo "$HEADER" | awk -F'\t' '
{
    for(i=1;i<=NF;i++)
        if($i=="fastq_ftp") print i
}')

MD5_COL=$(echo "$HEADER" | awk -F'\t' '
{
    for(i=1;i<=NF;i++)
        if($i=="fastq_md5") print i
}')


if [ -z "$RUN_COL" ] || [ -z "$FTP_COL" ] || [ -z "$MD5_COL" ]; then
    echo "[ERROR] ENA_RunTable.tsv 缺少必要字段"
    exit 1
fi


echo "=============================================="
echo "[INFO] ENA metadata : $META"
echo "[INFO] FASTQ output : $FASTQ"
echo "[INFO] run column    : $RUN_COL"
echo "[INFO] ftp column    : $FTP_COL"
echo "[INFO] md5 column    : $MD5_COL"
echo "=============================================="


# ============================================================
# 主循环
# ============================================================

tail -n +2 "$META" |
while IFS=$'\t' read -r -a COLS
do

    RUN="${COLS[$((RUN_COL-1))]}"
    FTP_FIELD="${COLS[$((FTP_COL-1))]}"
    MD5_FIELD="${COLS[$((MD5_COL-1))]}"

    # 清除 Windows CR
    RUN="${RUN//$'\r'/}"
    FTP_FIELD="${FTP_FIELD//$'\r'/}"
    MD5_FIELD="${MD5_FIELD//$'\r'/}"

    [ -z "$RUN" ] && continue

    echo
    echo "=============================================="
    echo "[INFO] Run: $RUN"
    echo "=============================================="

    # 如果没有 FASTQ 地址
    if [ -z "$FTP_FIELD" ]; then
        echo "[WARNING] $RUN 没有 fastq_ftp"
        printf "%s\t%s\n" "$RUN" "NO_FASTQ_URL" >> "$FAILED_LOG"
        continue
    fi


    # 一个 SRR 可能有多个 fastq
    IFS=';' read -r -a URLS <<< "$FTP_FIELD"
    IFS=';' read -r -a MD5S <<< "$MD5_FIELD"


    for i in "${!URLS[@]}"
    do

        URL="${URLS[$i]}"
        EXPECTED_MD5="${MD5S[$i]:-}"

        [ -z "$URL" ] && continue

        # ENA 返回的是 ftp.sra.ebi.ac.uk/...，转成 HTTPS
        URL="https://${URL}"

        FILE=$(basename "$URL")
        OUT="${FASTQ}/${FILE}"

        echo
        echo "[INFO] File : $FILE"
        echo "[INFO] URL  : $URL"


        # ====================================================
        # 如果文件已经存在，先做 MD5
        # ====================================================

        if [ -s "$OUT" ] && [ -n "$EXPECTED_MD5" ]; then

            LOCAL_MD5=$(md5sum "$OUT" | awk '{print $1}')

            if [ "$LOCAL_MD5" = "$EXPECTED_MD5" ]; then
                echo "[OK] 已存在且 MD5 正确，跳过"
                continue
            else
                echo "[WARNING] 文件存在但 MD5 不正确"
                echo "[INFO] 尝试断点续传"
            fi

        elif [ -s "$OUT" ]; then

            echo "[INFO] 文件已存在，但 ENA 无 MD5；继续跳过"
            continue

        fi


        # ====================================================
        # 下载
        # ====================================================

        echo "[INFO] 开始下载..."

        wget \
            -c \
            --tries=20 \
            --timeout=120 \
            --read-timeout=120 \
            --waitretry=10 \
            --retry-connrefused \
            --no-check-certificate \
            -O "$OUT" \
            "$URL"

        STATUS=$?

        if [ "$STATUS" -ne 0 ]; then
            echo "[ERROR] 下载失败: $FILE"
            printf "%s\t%s\t%s\n" \
                "$RUN" "$FILE" "DOWNLOAD_FAILED" \
                >> "$FAILED_LOG"
            continue
        fi


        # ====================================================
        # MD5 校验
        # ====================================================

        if [ -n "$EXPECTED_MD5" ]; then

            echo "[INFO] MD5 校验..."

            LOCAL_MD5=$(md5sum "$OUT" | awk '{print $1}')

            if [ "$LOCAL_MD5" = "$EXPECTED_MD5" ]; then

                echo "[OK] MD5 PASS"

            else

                echo "[ERROR] MD5 FAIL"
                echo "[EXPECTED] $EXPECTED_MD5"
                echo "[LOCAL]    $LOCAL_MD5"

                printf "%s\t%s\t%s\n" \
                    "$RUN" "$FILE" "MD5_FAILED" \
                    >> "$FAILED_LOG"

                continue
            fi

        fi


        # ====================================================
        # gzip 完整性
        # ====================================================

        echo "[INFO] gzip integrity check..."

        if gzip -t "$OUT"; then
            echo "[OK] gzip PASS"
        else
            echo "[ERROR] gzip FAIL"

            printf "%s\t%s\t%s\n" \
                "$RUN" "$FILE" "GZIP_FAILED" \
                >> "$FAILED_LOG"

            continue
        fi


        echo "[DONE] $FILE"

    done

done 2>&1 | tee "$DOWNLOAD_LOG"


echo
echo "=============================================="
echo "[DONE] 下载流程结束"
echo
echo "FASTQ:"
echo "$FASTQ"
echo
echo "LOG:"
echo "$DOWNLOAD_LOG"
echo
echo "FAILED:"
echo "$FAILED_LOG"
echo "=============================================="
