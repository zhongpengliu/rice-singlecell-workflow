#!/usr/bin/env bash
set -uo pipefail
shopt -s nullglob

# ============================================================
# Step 8：SRA → Cell Ranger ARC 可读取的 Multiome FASTQ
#
# 默认：每批 4 个 SRR，每个 SRR 的工具线程参数为 16。
# GEX：R1 >= 28 bp，R2 >= 90 bp（沿用本项目的长度检查）。
# ATAC：两个 49/50 bp DNA read、8 bp I1、16/24 bp I2。
# 保留每个 SRR 的独立目录，不合并 Rep1、Rep2。
# ============================================================

# ------------------------------------------------------------
# 8.1 路径、并发参数和依赖
# ------------------------------------------------------------

ROOT="${ROOT:-$HOME/rice_singlecell_atlas}"
MANIFEST="$ROOT/metadata/Multiome_SRR_manifest.tsv"
SRA_DIR="$ROOT/sra"
OUT_DIR="$ROOT/fastq"
TMP_DIR="$ROOT/fastq_tmp"
LOG_DIR="$ROOT/logs/sra_to_fastq"

JOBS="${JOBS:-4}"
THREADS="${THREADS:-16}"
CPU_BUDGET="${SLURM_CPUS_PER_TASK:-64}"

for value in "$JOBS" "$THREADS" "$CPU_BUDGET"; do
    if [[ ! "$value" =~ ^[1-9][0-9]*$ ]]; then
        echo "[ERROR] 并发数、线程数和 CPU 数必须为正整数"
        exit 1
    fi
done

if (( JOBS * THREADS > CPU_BUDGET )); then
    echo "[ERROR] JOBS=$JOBS × THREADS=$THREADS 超过 CPU 预算 $CPU_BUDGET"
    exit 1
fi

for tool in fasterq-dump vdb-validate pigz gzip awk flock; do
    if ! command -v "$tool" >/dev/null 2>&1; then
        echo "[ERROR] 找不到工具：${tool}，请在 singlecell 环境中运行"
        exit 1
    fi
done

[[ -s "$MANIFEST" ]] || { echo "[ERROR] manifest 不存在或为空：$MANIFEST"; exit 1; }
mkdir -p "$OUT_DIR" "$TMP_DIR" "$LOG_DIR" || exit 1

# 防止两次 Step8 同时操作同一批临时文件和输出。
exec 9>"$TMP_DIR/.step08.lock" || exit 1
flock -n 9 || { echo "[ERROR] 已有 Step8 在使用此项目目录"; exit 1; }

# ------------------------------------------------------------
# 8.2 检查 Step7 的 7 列清单，生成 4 列任务表
# ------------------------------------------------------------

TASKS="$TMP_DIR/tasks.tsv"

if ! awk -F '\t' '
function fail(message) {
    print "[ERROR] manifest：" message > "/dev/stderr"
    failed = 1
    exit 1
}
{
    sub(/\r$/, "", $0)
}
NR == 1 {
    if ($0 != "Sample_ID\tTissue\tTreatment\tStage\tModality\tGSM\tSRR")
        fail("表头与 Step7 输出不一致")
    next
}
{
    if (NF != 7) fail("第 " NR " 行不是 7 列")
    if ($1 !~ /^[A-Za-z0-9_]+_Rep[12]$/) fail("非法 Sample_ID：" $1)
    if ($5 != "GEX" && $5 != "ATAC") fail("未知 Modality：" $5)
    if ($6 !~ /^GSM[0-9]+$/ || $7 !~ /^SRR[0-9]+$/) fail("非法 GSM/SRR：第 " NR " 行")
    if (seen[$7]++) fail("重复 SRR：" $7)
    counts[$5]++
    print $1 "\t" $5 "\t" $6 "\t" $7
}
END {
    if (!failed && (counts["GEX"] != 31 || counts["ATAC"] != 98))
        fail("本项目应有 31 个 GEX 和 98 个 ATAC SRR")
}
' "$MANIFEST" > "$TASKS.tmp"; then
    rm -f -- "$TASKS.tmp"
    exit 1
fi

mv -- "$TASKS.tmp" "$TASKS" || exit 1
echo "[CONFIG] 每批 $JOBS 个 SRR | 每个工具 $THREADS 线程 | CPU 预算 $CPU_BUDGET"

# ------------------------------------------------------------
# 8.3 单个 SRR：检查完成状态和 SRA
# ------------------------------------------------------------

process_one() {
    local SAMPLE="$1" MODALITY="$2" GSM="$3" SRR="$4"
    local SRA="$SRA_DIR/$SRR/$SRR.sra"
    local TMP="$TMP_DIR/$SRR"
    local OUT="$OUT_DIR/$SAMPLE/$MODALITY/$SRR"
    local PREFIX="$OUT/${SAMPLE}_S1_L001"
    local F L TYPE i N50=0 NI1=0 NI2=0 COMPLETE=1
    local -a EXPECTED TYPES FILES LENGTHS READ_TYPES EXISTING

    echo "[START] $SAMPLE | $MODALITY | $GSM | $SRR"

    TYPES=(R1 R2)
    [[ "$MODALITY" == "ATAC" ]] && TYPES+=(I1 I2)
    EXPECTED=()
    for TYPE in "${TYPES[@]}"; do
        EXPECTED+=("${PREFIX}_${TYPE}_001.fastq.gz")
    done

    # 有 .done 时，仍检查文件数、非空和 gzip 完整性。
    if [[ -f "$OUT/.done" ]]; then
        EXISTING=("$OUT"/*.fastq.gz)
        [[ "${#EXISTING[@]}" -eq "${#EXPECTED[@]}" ]] || COMPLETE=0
        for F in "${EXPECTED[@]}"; do
            [[ -s "$F" ]] || COMPLETE=0
        done
        if [[ "$COMPLETE" -eq 1 ]] && gzip -t "${EXPECTED[@]}"; then
            echo "[SKIP] ${SRR}：已完成且 gzip 检查通过"
            return 0
        fi
        echo "[RETRY] ${SRR}：完成标记与输出不符，将重新转换此 SRR"
        rm -f -- "$OUT/.done" || return 1
    fi

    [[ -s "$SRA" ]] || { echo "[ERROR] SRA 不存在：$SRA"; return 1; }
    vdb-validate "$SRA" || { echo "[ERROR] SRA 校验失败：$SRR"; return 1; }

    # 仅清理当前 SRR；清单中的路径字段已经在 8.2 验证。
    rm -rf -- "$TMP" "$OUT" || return 1
    mkdir -p "$TMP" "$OUT" || return 1

    # --------------------------------------------------------
    # 8.4 拆分读段：同一 spot 的所有 read 使用相同名称
    # --------------------------------------------------------

    if [[ "$MODALITY" == "GEX" ]]; then
        fasterq-dump "$SRA" \
            --split-files \
            --seq-defline '@$ac.$si' --qual-defline '+' \
            -e "$THREADS" -t "$TMP" -O "$TMP" || return 1

        FILES=("$TMP/${SRR}_1.fastq" "$TMP/${SRR}_2.fastq")
        READ_TYPES=(R1 R2)
    else
        fasterq-dump "$SRA" \
            --include-technical --split-files \
            --seq-defline '@$ac.$si' --qual-defline '+' \
            -e "$THREADS" -t "$TMP" -O "$TMP" || return 1

        FILES=(
            "$TMP/${SRR}_1.fastq" "$TMP/${SRR}_2.fastq"
            "$TMP/${SRR}_3.fastq" "$TMP/${SRR}_4.fastq"
        )
        READ_TYPES=()
    fi

    EXISTING=("$TMP"/*.fastq)
    if [[ "${#EXISTING[@]}" -ne "${#FILES[@]}" ]]; then
        echo "[ERROR] ${SRR}：FASTQ 数量异常，实际 ${#EXISTING[@]}，预期 ${#FILES[@]}"
        return 1
    fi

    # --------------------------------------------------------
    # 8.5 检查首条 FASTQ 记录，识别 read 类型
    # --------------------------------------------------------

    LENGTHS=()
    for F in "${FILES[@]}"; do
        [[ -s "$F" ]] || { echo "[ERROR] FASTQ 缺失：$F"; return 1; }

        L=$(awk '
            NR == 1 { if ($0 !~ /^@/) exit 1 }
            NR == 2 { n = length($0); if (n == 0) exit 1 }
            NR == 3 { if ($0 !~ /^\+/) exit 1 }
            NR == 4 { if (length($0) != n) exit 1; print n; exit }
            END { if (NR < 4) exit 1 }
        ' "$F") || { echo "[ERROR] FASTQ 首条记录异常：$F"; return 1; }

        LENGTHS+=("$L")

        if [[ "$MODALITY" == "ATAC" ]]; then
            case "$L" in
                8)     TYPE=I1; NI1=$((NI1 + 1)) ;;
                16|24) TYPE=I2; NI2=$((NI2 + 1)) ;;
                49|50)
                    N50=$((N50 + 1))
                    [[ "$N50" -eq 1 ]] && TYPE=R1 || TYPE=R2
                    ;;
                *) echo "[ERROR] ATAC 未知长度：$SRR | $F = $L bp"; return 1 ;;
            esac
            READ_TYPES+=("$TYPE")
        fi
    done

    echo "[CHECK] $SRR | $MODALITY | read 长度：${LENGTHS[*]}"

    if [[ "$MODALITY" == "GEX" ]]; then
        if (( LENGTHS[0] < 28 || LENGTHS[1] < 90 )); then
            echo "[ERROR] GEX 不符合本项目 R1 >= 28、R2 >= 90 的条件：$SRR"
            return 1
        fi
    elif [[ "$N50" -ne 2 || "$NI1" -ne 1 || "$NI2" -ne 1 ]]; then
        echo "[ERROR] ATAC 必须有两个 DNA read、一个 I1、一个 I2：$SRR"
        return 1
    fi

    # --------------------------------------------------------
    # 8.6 压缩、检查，最后才写 .done
    # --------------------------------------------------------

    for (( i=0; i<${#FILES[@]}; i++ )); do
        TYPE="${READ_TYPES[$i]}"
        echo "[MAP] ${FILES[$i]##*/} (${LENGTHS[$i]} bp) → $TYPE"
        pigz -p "$THREADS" -c "${FILES[$i]}" \
            > "${PREFIX}_${TYPE}_001.fastq.gz" || return 1
    done

    gzip -t "${EXPECTED[@]}" || { echo "[ERROR] gzip 检查失败：$SRR"; return 1; }
    rm -rf -- "$TMP" || return 1
    printf '%s\t%s\t%s\t%s\n' "$SAMPLE" "$MODALITY" "$GSM" "$SRR" \
        > "$OUT/.done" || return 1
    echo "[OK] $SRR"
}

# ------------------------------------------------------------
# 8.7 每批最多 JOBS 个 SRR；逐个 PID 等待并回收退出状态
# ------------------------------------------------------------

FAILED=0
PIDS=()
BATCH_ROWS=()
FAILED_LIST="$LOG_DIR/failed_SRRs.tsv"
printf 'Sample_ID\tModality\tGSM\tSRR\n' > "$FAILED_LIST" || exit 1

while IFS=$'\t' read -r SAMPLE MODALITY GSM SRR; do
    echo "[QUEUE] $SAMPLE | $MODALITY | $SRR | 日志：$LOG_DIR/$SRR.log"
    process_one "$SAMPLE" "$MODALITY" "$GSM" "$SRR" \
        > "$LOG_DIR/$SRR.log" 2>&1 &
    PIDS+=("$!")
    BATCH_ROWS+=("$SAMPLE"$'\t'"$MODALITY"$'\t'"$GSM"$'\t'"$SRR")

    if [[ "${#PIDS[@]}" -ge "$JOBS" ]]; then
        for (( i=0; i<${#PIDS[@]}; i++ )); do
            if ! wait "${PIDS[$i]}"; then
                FAILED=1
                printf '%s\n' "${BATCH_ROWS[$i]}" >> "$FAILED_LIST" || exit 1
                echo "[ERROR] ${BATCH_ROWS[$i]}，请查看对应 SRR 日志"
            fi
        done
        PIDS=()
        BATCH_ROWS=()
    fi
done < "$TASKS"

for (( i=0; i<${#PIDS[@]}; i++ )); do
    if ! wait "${PIDS[$i]}"; then
        FAILED=1
        printf '%s\n' "${BATCH_ROWS[$i]}" >> "$FAILED_LIST" || exit 1
        echo "[ERROR] ${BATCH_ROWS[$i]}，请查看对应 SRR 日志"
    fi
done

# ------------------------------------------------------------
# 8.8 按本次清单汇总，不把其他目录的旧文件算进来
# ------------------------------------------------------------

DONE=0
FASTQ=0
EXPECTED_FASTQ=0
while IFS=$'\t' read -r SAMPLE MODALITY GSM SRR; do
    OUT="$OUT_DIR/$SAMPLE/$MODALITY/$SRR"
    FILES=("$OUT"/*.fastq.gz)
    NFILES=2
    [[ "$MODALITY" == "ATAC" ]] && NFILES=4
    EXPECTED_FASTQ=$((EXPECTED_FASTQ + NFILES))
    FASTQ=$((FASTQ + ${#FILES[@]}))

    if [[ -f "$OUT/.done" && "${#FILES[@]}" -eq "$NFILES" ]]; then
        DONE=$((DONE + 1))
    else
        FAILED=1
        echo "[ERROR] 未完成：${SRR}，请查看 $LOG_DIR/$SRR.log"
    fi
done < "$TASKS"

echo "[SUMMARY] SRR 完成数：$DONE / 129 | FASTQ 数量：$FASTQ / $EXPECTED_FASTQ"

if [[ "$DONE" -eq 129 && "$FASTQ" -eq "$EXPECTED_FASTQ" && "$FAILED" -eq 0 ]]; then
    echo "[OK] Step 8 全部完成：$OUT_DIR"
else
    echo "[ERROR] Step 8 存在失败，清单：$FAILED_LIST"
    exit 1
fi
