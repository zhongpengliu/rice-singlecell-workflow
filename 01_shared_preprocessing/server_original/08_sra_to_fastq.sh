#!/usr/bin/env bash
set -uo pipefail

# ============================================================
# Step 8：SRA → 10x Multiome FASTQ
#
# 并发：
#   4 SRR × 16线程 = 64 CPU
#
# GEX：
#   R1 >= 28 bp
#   R2 >= 90 bp
#
# ATAC：
#   R1/R2 = 50 bp
#   I1    = 8 bp
#   I2    = 16 或 24 bp
# ============================================================

# ------------------------------------------------------------
# 8.1 参数
# ------------------------------------------------------------

ROOT="$HOME/rice_singlecell_atlas"

MANIFEST="$ROOT/metadata/Multiome_SRR_manifest.tsv"
SRA_DIR="$ROOT/sra"
OUT_DIR="$ROOT/fastq"
TMP_DIR="$ROOT/fastq_tmp"

JOBS=129
THREADS=2

mkdir -p "$OUT_DIR" "$TMP_DIR"


# ------------------------------------------------------------
# 8.2 单个SRR
# ------------------------------------------------------------

process_one() {

    local SAMPLE="$1"
    local MODALITY="$2"
    local GSM="$3"
    local SRR="$4"

    local SRA="$SRA_DIR/$SRR/$SRR.sra"
    local TMP="$TMP_DIR/$SRR"
    local OUT="$OUT_DIR/$SAMPLE/$MODALITY/$SRR"

    echo "[START] $SAMPLE | $MODALITY | $SRR"


    # 1. 已完成直接跳过
    if [[ -f "$OUT/.done" ]]; then
        echo "[SKIP] $SRR"
        return 0
    fi


    # 2. 检查SRA
    if [[ ! -s "$SRA" ]]; then
        echo "[ERROR] SRA不存在：$SRR"
        return 1
    fi

    if ! vdb-validate "$SRA" >/dev/null 2>&1; then
        echo "[ERROR] SRA校验失败：$SRR"
        return 1
    fi


    # 3. 清理失败残留
    rm -rf "$TMP" "$OUT"
    mkdir -p "$TMP" "$OUT"


    # ========================================================
    # 8.3 GEX
    # ========================================================

    if [[ "$MODALITY" == "GEX" ]]; then

        fasterq-dump \
            "$SRA" \
            --split-files \
            -e "$THREADS" \
            -t "$TMP" \
            -O "$TMP" || return 1

        F1="$TMP/${SRR}_1.fastq"
        F2="$TMP/${SRR}_2.fastq"

        if [[ ! -s "$F1" || ! -s "$F2" ]]; then
            echo "[ERROR] GEX FASTQ缺失：$SRR"
            return 1
        fi

        L1=$(awk 'NR==2{print length($0);exit}' "$F1")
        L2=$(awk 'NR==2{print length($0);exit}' "$F2")

        echo "[CHECK] $SRR GEX = $L1/$L2"

        # 10x GEX需要：
        # R1至少包含28 bp barcode+UMI
        # R2至少满足转录本测序长度
        if (( L1 < 28 || L2 < 90 )); then
            echo "[ERROR] GEX结构异常：$SRR = $L1/$L2"
            return 1
        fi

        pigz -p "$THREADS" -c "$F1" \
            > "$OUT/${SAMPLE}_S1_L001_R1_001.fastq.gz"

        pigz -p "$THREADS" -c "$F2" \
            > "$OUT/${SAMPLE}_S1_L001_R2_001.fastq.gz"


    # ========================================================
    # 8.4 ATAC
    # ========================================================

    elif [[ "$MODALITY" == "ATAC" ]]; then

        fasterq-dump \
            "$SRA" \
            --include-technical \
            --split-files \
            -e "$THREADS" \
            -t "$TMP" \
            -O "$TMP" || return 1

        FILES=(
            "$TMP/${SRR}_1.fastq"
            "$TMP/${SRR}_2.fastq"
            "$TMP/${SRR}_3.fastq"
            "$TMP/${SRR}_4.fastq"
        )

        for F in "${FILES[@]}"; do
            if [[ ! -s "$F" ]]; then
                echo "[ERROR] ATAC FASTQ缺失：$SRR"
                return 1
            fi
        done


        # ----------------------------------------------------
        # 根据read长度识别R1/R2/I1/I2
        # ----------------------------------------------------

        R1=""
        R2=""
        I1=""
        I2=""
        N50=0
        STRUCT=""

        for F in "${FILES[@]}"; do

            L=$(awk 'NR==2{print length($0);exit}' "$F")

            [[ -z "$STRUCT" ]] || STRUCT+="/"
            STRUCT+="$L"

            case "$L" in

                8)
                    I1="$F"
                    ;;

                16|24)
                    I2="$F"
                    ;;

                50)
                    N50=$((N50 + 1))

                    if [[ "$N50" -eq 1 ]]; then
                        R1="$F"
                    elif [[ "$N50" -eq 2 ]]; then
                        R2="$F"
                    fi
                    ;;

                *)
                    echo "[ERROR] ATAC未知长度：$SRR = $STRUCT"
                    return 1
                    ;;
            esac

        done

        echo "[CHECK] $SRR ATAC = $STRUCT"


        # 必须：
        # 2 × 50 bp biological reads
        # 1 × 8 bp index
        # 1 × 16/24 bp barcode/index
        if [[ "$N50" -ne 2 ||
              -z "$R1" ||
              -z "$R2" ||
              -z "$I1" ||
              -z "$I2" ]]; then

            echo "[ERROR] ATAC结构异常：$SRR = $STRUCT"
            return 1
        fi


        pigz -p "$THREADS" -c "$R1" \
            > "$OUT/${SAMPLE}_S1_L001_R1_001.fastq.gz"

        pigz -p "$THREADS" -c "$R2" \
            > "$OUT/${SAMPLE}_S1_L001_R2_001.fastq.gz"

        pigz -p "$THREADS" -c "$I1" \
            > "$OUT/${SAMPLE}_S1_L001_I1_001.fastq.gz"

        pigz -p "$THREADS" -c "$I2" \
            > "$OUT/${SAMPLE}_S1_L001_I2_001.fastq.gz"


    else

        echo "[ERROR] 未知Modality：$MODALITY"
        return 1

    fi


    # --------------------------------------------------------
    # 8.5 完成检查
    # --------------------------------------------------------

    if ! gzip -t "$OUT"/*.fastq.gz; then
        echo "[ERROR] gzip失败：$SRR"
        return 1
    fi

    touch "$OUT/.done"
    rm -rf "$TMP"

    echo "[OK] $SRR"
}


export -f process_one
export SRA_DIR OUT_DIR TMP_DIR THREADS


# ------------------------------------------------------------
# 8.6 从7列manifest生成任务
#
# 1 Sample_ID
# 5 Modality
# 6 GSM
# 7 SRR
# ------------------------------------------------------------

TASKS="$TMP_DIR/tasks.tsv"

awk -F'\t' '
NR>1 {
    gsub(/\r$/, "", $7)
    print $1 "\t" $5 "\t" $6 "\t" $7
}
' "$MANIFEST" > "$TASKS"

N=$(wc -l < "$TASKS")

if [[ "$N" -ne 129 ]]; then
    echo "[ERROR] manifest SRR数 = $N"
    exit 1
fi


# ------------------------------------------------------------
# 8.7 4个SRR并发
# ------------------------------------------------------------

FAILED=0
RUNNING=0

while IFS=$'\t' read -r SAMPLE MODALITY GSM SRR
do

    process_one "$SAMPLE" "$MODALITY" "$GSM" "$SRR" &

    RUNNING=$((RUNNING + 1))

    if [[ "$RUNNING" -ge "$JOBS" ]]; then

        wait -n || FAILED=1
        RUNNING=$((RUNNING - 1))

    fi

done < "$TASKS"


while [[ "$RUNNING" -gt 0 ]]
do
    wait -n || FAILED=1
    RUNNING=$((RUNNING - 1))
done


# ------------------------------------------------------------
# 8.8 最终统计
# ------------------------------------------------------------

DONE=$(find "$OUT_DIR" -type f -name '.done' | wc -l)
FASTQ=$(find "$OUT_DIR" -type f -name '*.fastq.gz' | wc -l)

echo
echo "========================================"
echo "Step 8"
echo "========================================"
echo "SRR完成数  : $DONE / 129"
echo "FASTQ数量  : $FASTQ / 454"

if [[ "$DONE" -eq 129 && "$FASTQ" -eq 454 && "$FAILED" -eq 0 ]]; then
    echo "[OK] Step 8全部完成"
else
    echo "[ERROR] Step 8存在未完成SRR"
    exit 1
fi

