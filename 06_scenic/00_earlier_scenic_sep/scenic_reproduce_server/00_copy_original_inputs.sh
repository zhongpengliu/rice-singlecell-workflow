#!/usr/bin/env bash
set -euo pipefail

# 功能：把已下载的原始资料复制到新目录，供从头整理和建库。
# 输入：旧 scenic 目录中的 CIS-BP 原始表/PWM、PlantTFDB 三个文件、
#       RAP–MSU 对照表，以及完整 create_cisTarget_databases 工具目录。
# 输出：新目录各 original/、RAP–MSU 文件和 tools/ 中的建库工具。
# 只读取原始资料；不复制旧的 final、feather、loom 或计算结果。

OLD="/public/home/liuzhongpeng/rice_singlecell_atlas/scenic"
NEW="/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce"

# 按列出的优先顺序选择存在的原始输入。已复制的同名文件不会覆盖。
copy_input() {
    local destination="$1"
    shift
    local source
    for source in "$@"; do
        if [[ -f "${source}" && -s "${source}" ]]; then
            mkdir -p "$(dirname "${destination}")"
            if [[ ! -e "${destination}" ]]; then
                cp "${source}" "${destination}"
            fi
            cmp -s "${source}" "${destination}" || {
                echo "同名原始输入内容不同：${destination}" >&2
                exit 1
            }
            echo "原始文件：${source} -> ${destination}"
            return
        fi
        if [[ -d "${source}" ]]; then
            # 空目录不作为输入，继续尝试后面的原始文件位置。
            [[ -n "$(find "${source}" -type f -print -quit)" ]] || continue
            if [[ -d "${destination}" ]]; then
                diff -qr "${source}" "${destination}" || {
                    echo "原始目录内容不同：${destination}" >&2
                    exit 1
                }
                echo "原始目录已存在：${destination}"
                return
            fi
            local staging="${destination}.copying"
            [[ ! -e "${staging}" ]] || {
                echo "上次复制未完成，请检查：${staging}" >&2
                exit 1
            }
            mkdir -p "$(dirname "${destination}")"
            cp -R "${source}" "${staging}"
            mv "${staging}" "${destination}"
            diff -qr "${source}" "${destination}"
            echo "原始目录：${source} -> ${destination}"
            return
        fi
    done
    echo "找不到原始输入，目标：${destination}" >&2
    printf '已查找：%s\n' "$@" >&2
    exit 1
}

# 1. CIS-BP：优先用其 original/，也支持最初解压到 scenic 根目录的文件。
copy_input "${NEW}/reference/CISBP_3.10_rice/original/TF_Information_all_motifs_plus.txt" \
    "${OLD}/reference/CISBP_3.10_rice/original/TF_Information_all_motifs_plus.txt" \
    "${OLD}/TF_Information_all_motifs_plus.txt"
copy_input "${NEW}/reference/CISBP_3.10_rice/original/pwms_all_motifs" \
    "${OLD}/reference/CISBP_3.10_rice/original/pwms_all_motifs" \
    "${OLD}/pwms_all_motifs"

# 2. PlantTFDB：下载的三个文件原样复制。
for filename in Osj_TF_binding_motifs.meme.gz Osj_TF_binding_motifs_information.txt Osj_TF_list.txt.gz; do
    copy_input "${NEW}/reference/PlantTFDB_v5_rice/original/${filename}" \
        "${OLD}/reference/PlantTFDB_v5_rice/original/${filename}" \
        "${OLD}/reference/${filename}" \
        "${OLD}/${filename}"
done

# 3. 官方 RAP–MSU 对照表。
copy_input "${NEW}/reference/MSU7_motif_inputs/04_MSU7_ID_mapping/RAP-MSU.txt.gz" \
    "${OLD}/reference/MSU7_motif_inputs/04_MSU7_ID_mapping/RAP-MSU.txt.gz"

# 4. 复制完整建库工具；主程序依赖同目录的其他 Python 文件。
copy_input "${NEW}/tools/create_cisTarget_databases" \
    "${OLD}/tools/create_cisTarget_databases"

for filename in create_cistarget_motif_databases.py cistarget_db.py; do
    [[ -s "${NEW}/tools/create_cisTarget_databases/${filename}" ]] || {
        echo "建库工具缺少非空文件：${filename}" >&2
        exit 1
    }
done

echo "原始输入准备完成。按 README 从第 1 步提取 TSS 序列开始。"
