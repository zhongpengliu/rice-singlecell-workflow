#!/usr/bin/env python3
"""下载 JASPAR 2026 中的水稻 motif 及 RAP–MSU ID 对照表。

说明：
1. JASPAR 按物种分类，不按 MSU7/RAP 注释版本分类。
2. 同时查询日本晴分类（tax_id=39947）和通用水稻分类（tax_id=4530），
   后续再由 Step23_2B 只保留能唯一映射到 MSU7 的 TF。
3. CORE 与 UNVALIDATED 分开保存，不混合证据等级。
4. 仅使用 Python 标准库，不依赖 pandas。
"""

import argparse
import csv
import gzip
import json
import shutil
import time
import urllib.parse
import urllib.request
from pathlib import Path


API = "https://jaspar.elixir.no/api/v1/matrix/"
RAP_MSU_URL = "https://rapdb.dna.naro.go.jp/download/archive/build5/RAP-MSU.txt.gz"
TAX_IDS = "39947,4530"
COLLECTIONS = ("CORE", "UNVALIDATED")


def request(url, attempts=3):
    """读取公开 URL；短暂网络错误时最多重试三次。"""
    req = urllib.request.Request(
        url,
        headers={"User-Agent": "rice-scenic-reference-preparation/1.0"},
    )
    last_error = None
    for attempt in range(1, attempts + 1):
        try:
            return urllib.request.urlopen(req, timeout=120)
        except Exception as exc:
            last_error = exc
            if attempt < attempts:
                time.sleep(3 * attempt)
    raise RuntimeError(f"下载失败：{url}\n{last_error}") from last_error


def read_json_url(url):
    with request(url) as response:
        return json.load(response)


def download_file(url, output, force=False):
    if output.is_file() and output.stat().st_size > 0 and not force:
        print("已存在，跳过：", output)
        return
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = output.with_suffix(output.suffix + ".part")
    with request(url) as response, temporary.open("wb") as handle:
        shutil.copyfileobj(response, handle)
    temporary.replace(output)
    print("已下载：", output)


def get_collection_index(collection):
    """获取一个 collection 的全部水稻最新版本矩阵，处理 API 分页。"""
    query = urllib.parse.urlencode(
        {
            "collection": collection,
            "tax_id": TAX_IDS,
            "version": "latest",
            "page_size": 1000,
        }
    )
    url = API + "?" + query
    profiles = {}

    while url:
        page = read_json_url(url)
        for row in page["results"]:
            profiles[row["matrix_id"]] = row
        url = page["next"]

    return [profiles[key] for key in sorted(profiles)]


def valid_profile_json(path, matrix_id):
    try:
        with path.open() as handle:
            profile = json.load(handle)
        return profile.get("matrix_id") == matrix_id and set(profile.get("pfm", {})) == set("ACGT")
    except (OSError, ValueError, TypeError):
        return False


def download_collection(collection, original_dir, force=False):
    collection_dir = original_dir / collection
    profile_dir = collection_dir / "profiles_json"
    profile_dir.mkdir(parents=True, exist_ok=True)

    index = get_collection_index(collection)
    with (collection_dir / "index.json").open("w") as handle:
        json.dump(index, handle, indent=2, ensure_ascii=False)

    summary_rows = []
    for position, item in enumerate(index, start=1):
        matrix_id = item["matrix_id"]
        output = profile_dir / f"{matrix_id}.json"

        if force or not valid_profile_json(output, matrix_id):
            profile = read_json_url(item["url"])
            with output.open("w") as handle:
                json.dump(profile, handle, indent=2, ensure_ascii=False)
        else:
            with output.open() as handle:
                profile = json.load(handle)

        species = ";".join(
            f"{x.get('tax_id', '')}:{x.get('name', '')}"
            for x in profile.get("species", [])
        )
        summary_rows.append(
            {
                "matrix_id": matrix_id,
                "tf_name": profile.get("name", ""),
                "collection": collection,
                "species": species,
                "data_type": profile.get("type", ""),
                "uniprot_ids": ";".join(profile.get("uniprot_ids") or []),
                "pubmed_ids": ";".join(str(x) for x in (profile.get("pubmed_ids") or [])),
                "source": profile.get("source", ""),
            }
        )
        print(f"{collection}: {position}/{len(index)} {matrix_id} {profile.get('name', '')}")

    fields = [
        "matrix_id", "tf_name", "collection", "species", "data_type",
        "uniprot_ids", "pubmed_ids", "source",
    ]
    with (collection_dir / "metadata.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(summary_rows)

    print(f"{collection} 下载完成：{len(index)} 个最新版本 motif")


def check_rap_msu(path):
    """检查下载文件确实是可读取的 gzip 两列表。"""
    with gzip.open(path, "rt") as handle:
        first = handle.readline().rstrip("\n").split("\t")
    if len(first) < 2 or not first[0].lower().startswith("os"):
        raise ValueError(f"RAP–MSU 文件格式异常：{path}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--outdir", required=True, help="JASPAR2026_MSU7 输出目录")
    parser.add_argument("--force", action="store_true", help="重新下载已经存在的文件")
    args = parser.parse_args()

    outdir = Path(args.outdir).expanduser().resolve()
    original_dir = outdir / "original"
    original_dir.mkdir(parents=True, exist_ok=True)

    for collection in COLLECTIONS:
        download_collection(collection, original_dir, force=args.force)

    rap_msu = original_dir / "RAP-MSU.txt.gz"
    download_file(RAP_MSU_URL, rap_msu, force=args.force)
    check_rap_msu(rap_msu)

    print("\n下载完成：", outdir)
    print("下一步运行 Step23_2B_Prepare_JASPAR2026_MSU7.py")


if __name__ == "__main__":
    main()
