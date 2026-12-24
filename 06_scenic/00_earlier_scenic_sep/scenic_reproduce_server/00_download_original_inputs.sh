#!/usr/bin/env bash
set -euo pipefail

# 功能：从官网下载 SCENIC 参考库的原始输入，作为复制脚本的替代方案。
# 输入：互联网连接；服务器已有 curl、python3、unzip、gzip、git、sha256sum。
# 输出：CIS-BP 水稻物种包、PlantTFDB 三个原始文件、RAP–MSU 对照表、建库工具。
# 下载位置与 00_copy_original_inputs.sh 相同，之后继续 README 的第 1 步。
# 已下载的非空文件保留；本脚本不运行参考整理、建库或 pySCENIC。

SCENIC="/public/home/liuzhongpeng/rice_singlecell_atlas/scenic_reproduce"
CISBP="${SCENIC}/reference/CISBP_3.10_rice/original"
PLANT="${SCENIC}/reference/PlantTFDB_v5_rice/original"
MAPPING="${SCENIC}/reference/MSU7_motif_inputs/04_MSU7_ID_mapping"
TOOL="${SCENIC}/tools/create_cisTarget_databases"

mkdir -p "${CISBP}" "${PLANT}" "${MAPPING}" "${SCENIC}/tools"

# 先写入 .part，下载成功后才改为正式文件名，避免把中断文件当作完整输入。
download() {
    local url="$1" file="$2"
    if [[ -s "${file}" ]]; then
        echo "已有文件，保留：${file}"
        return
    fi
    if ! curl --fail --location --retry 3 --connect-timeout 30 \
        "${url}" --output "${file}.part"; then
        echo "下载失败：${url}" >&2
        return 1
    fi
    mv "${file}.part" "${file}"
}

# 1. CIS-BP Build 3.10：官网表单选择 Oryza_sativa、TF info 和 PWMs。
# 官网返回临时 ZIP 地址，因此现场获取地址，不写死某一天的下载链接。
ARCHIVE="${CISBP}/Oryza_sativa_CISBP_3.10.zip"
if [[ ! -s "${ARCHIVE}" ]]; then
    curl --fail --location --retry 3 --connect-timeout 30 \
        --data-urlencode 'selSpec=Oryza_sativa' \
        --data-urlencode 'Spec[]=TF_Information' \
        --data-urlencode 'Spec[]=PWMs' \
        --data-urlencode 'submit=Download Species Archive!' \
        'https://cisbp.ccbr.utoronto.ca/bulk_archive.php' \
        --output "${CISBP}/download_response.html"

    python3 - "${CISBP}/download_response.html" > "${CISBP}/download_url.txt" <<'PY'
import html
import re
import sys
from pathlib import Path
from urllib.parse import urljoin, urlparse

page = Path(sys.argv[1]).read_text()
links = re.findall(r'''href\s*=\s*["']([^"']+\.zip)["']''', page, re.I)
for link in links:
    url = urljoin("https://cisbp.ccbr.utoronto.ca/", html.unescape(link))
    if urlparse(url).hostname == "cisbp.ccbr.utoronto.ca" and \
            Path(urlparse(url).path).name.startswith("Oryza_sativa_"):
        print(url)
        break
else:
    raise SystemExit("官网未返回水稻 ZIP 地址，请查看 download_response.html。")
PY

    download "$(cat "${CISBP}/download_url.txt")" "${ARCHIVE}"
fi

# 确认物种和版本后解压；后续脚本读取 plus 表和 pwms_all_motifs/。
# 若官网以后更新版本，停止并提示，避免把新版误记为 3.10。
python3 - "${ARCHIVE}" <<'PY'
import csv
import io
import sys
import zipfile
from pathlib import Path

with zipfile.ZipFile(sys.argv[1]) as archive:
    text = archive.read("TF_Information_all_motifs_plus.txt").decode("utf-8-sig")
    # 已有解压文件必须与下载包一致，避免新 ZIP 混用旧关系表或 PWM。
    for entry in archive.infolist():
        if entry.is_dir():
            continue
        file = Path(sys.argv[1]).parent / entry.filename
        if file.exists() and (not file.is_file() or file.read_bytes() != archive.read(entry)):
            raise SystemExit(f"已有原始文件与下载包不同，请核对：{file}")
rows = list(csv.DictReader(io.StringIO(text), delimiter="\t"))
if not rows or any(row["TF_Species"] != "Oryza_sativa" or
                   not row["TF_ID"].endswith("_3.10") for row in rows):
    raise SystemExit("下载包不是预期的 CIS-BP 3.10 水稻数据，请核对官网版本。")
print("CIS-BP 物种与版本：Oryza_sativa / 3.10")
PY
unzip -tq "${ARCHIVE}"
unzip -n -q "${ARCHIVE}" -d "${CISBP}"

# 2. PlantTFDB v5：日本晴 TF 清单、MEME 数学矩阵和 motif–TF 来源信息。
download 'https://planttfdb.gao-lab.org/download/TF_list/Osj_TF_list.txt.gz' \
    "${PLANT}/Osj_TF_list.txt.gz"
download 'https://planttfdb.gao-lab.org/download/motif/Osj_TF_binding_motifs.meme.gz' \
    "${PLANT}/Osj_TF_binding_motifs.meme.gz"
download 'https://planttfdb.gao-lab.org/download/motif/Osj_TF_binding_motifs_information.txt' \
    "${PLANT}/Osj_TF_binding_motifs_information.txt"
gzip -t "${PLANT}/Osj_TF_list.txt.gz" "${PLANT}/Osj_TF_binding_motifs.meme.gz"

# 3. RAP-DB 官方 RAP–MSU 对照表：后续将 CIS-BP TF ID 映射到 MSU7。
if ! download 'https://rapdb.dna.naro.go.jp/download/archive/build5/RAP-MSU.txt.gz' \
    "${MAPPING}/RAP-MSU.txt.gz"; then
    echo "若报 Could not resolve host，是服务器无法解析 RAP-DB 域名。" >&2
    echo "可在本机从上面的官网地址下载文件，再上传到：" >&2
    echo "${MAPPING}/RAP-MSU.txt.gz" >&2
    echo "上传后重新运行本脚本；已下载的文件会保留并跳过。" >&2
    exit 1
fi
gzip -t "${MAPPING}/RAP-MSU.txt.gz"

# 4. 下载完整建库工具；记录实际提交号，方便以后找回同一份工具代码。
if [[ ! -d "${TOOL}" ]]; then
    git clone --depth 1 --branch master \
        https://github.com/aertslab/create_cisTarget_databases.git "${TOOL}"
fi
git -C "${TOOL}" rev-parse HEAD > "${SCENIC}/tools/create_cisTarget_databases.commit.txt"
test -s "${TOOL}/create_cistarget_motif_databases.py"
test -s "${TOOL}/cistarget_db.py"

# 记录原始下载文件的校验值；保留 ZIP 和原始文件，后续可核对输入是否变化。
sha256sum "${ARCHIVE}" \
    "${PLANT}/Osj_TF_list.txt.gz" \
    "${PLANT}/Osj_TF_binding_motifs.meme.gz" \
    "${PLANT}/Osj_TF_binding_motifs_information.txt" \
    "${MAPPING}/RAP-MSU.txt.gz" \
    > "${SCENIC}/reference/download_SHA256SUMS.txt"

echo "原始参考下载完成：${SCENIC}/reference"
echo "下一步：python3 ${SCENIC}/scripts/prepare_gene_tss_fasta.py"

