"""第 11 步只下载一组编号资料。完成后查看 01_reference/raw/组名/ 和末行 PASS。"""
import argparse
import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.parse import quote

from check_ids import CHECKS, jaspar_index
from reference_common import ARCHIVE_ERRORS, RAW

# EBI 分发的日本晴 IRGSP-1.0 注释，含 RAP2022-09-01 基因模型。
ENSEMBL = "https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-63"
UGA = "https://rice.uga.edu/osa1r7_download"
ORYZA = "https://shigen.nig.ac.jp/rice/oryzabase"
UP = "https://rest.uniprot.org"
FIELDS = ("accession,id,reviewed,protein_name,gene_names,gene_primary,gene_synonym,"
          "gene_oln,gene_orf,organism_id,organism_name,xref_proteomes,xref_ensemblplants,"
          "xref_geneid,xref_refseq")

# 每行都是保存的原件名和官方下载地址。UniProt 仅取指定的日本晴参考蛋白组。
SOURCES = {
    "rap_ensembl": {
        "Oryza_sativa.IRGSP-1.0.63.gff3.gz":
            f"{ENSEMBL}/gff3/oryza_sativa/Oryza_sativa.IRGSP-1.0.63.gff3.gz",
        "Oryza_sativa.IRGSP-1.0.63.uniprot.tsv.gz":
            f"{ENSEMBL}/tsv/oryza_sativa/Oryza_sativa.IRGSP-1.0.63.uniprot.tsv.gz",
    },
    "msu7_proteins": {
        "osa1_r7.all_models.pep.fa.gz": f"{UGA}/osa1_r7.all_models.pep.fa.gz",
        "osa1_r7.all_models.functional_annotation.txt.gz":
            f"{UGA}/osa1_r7.all_models.functional_annotation.txt.gz",
    },
    "oryzabase": {
        "OryzabaseGeneListAll.tsv": f"{ORYZA}/gene/download?classtag=GENE_LIST",
        "RiceID_IRGSP1.0.zip": f"{ORYZA}/tool/riceIdChecker/download",
    },
    "uniprot": {
        "UP000059680.json": f"{UP}/proteomes/UP000059680.json",
        "UP000059680.tsv.gz":
            f"{UP}/uniprotkb/stream?query=proteome%3AUP000059680&format=tsv&compressed=true&fields={FIELDS}",
    },
}


def jaspar_sources():
    # 这些编号来自第 08 步，含历史及非日本晴引用，单独保存，不混入参考蛋白组。
    rows = jaspar_index()
    query = " OR ".join("accession:" + row["uniprot_id"] for row in rows)
    files = {
        "JASPAR2026_UniProtKB.json":
            f"{UP}/uniprotkb/search?query=({quote(query)})&format=json&size=50"
            "&fields=accession,id,reviewed,protein_name,gene_names,organism_id,organism_name,xref_proteomes",
        "AP003273.tsv":
            "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=AP003273&result=sequence"
            "&fields=accession,description,scientific_name,tax_id,cultivar&format=tsv",
    }
    for row in rows:
        if row["status"] == "deleted":
            uid, version = row["uniprot_id"], row["unisave_version"]
            files[f"{uid}.v{version}.txt"] = f"{UP}/unisave/{uid}?format=txt&versions={version}"
    return files


def download(group, local):
    target = RAW / group
    if target.exists() or target.is_symlink():
        raise FileExistsError(f"{target} 已存在，停止。请运行 check_ids.py {group}。")
    files = jaspar_sources() if group == "jaspar_ids" else SOURCES[group]
    if local is not None and not local.is_dir():
        raise FileNotFoundError(f"本地原件目录不存在 {local}")

    # 仅本次临时目录用于暂存。通过检查后再改成正式目录名。
    RAW.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=RAW, prefix=f".{group}-") as tmp:
        stage = Path(tmp) / group
        stage.mkdir()
        for name, url in files.items():
            if local is not None:
                print("本地导入", local / name, flush=True)
                shutil.copyfile(local / name, stage / name)
                continue
            print("下载", name, flush=True)
            progress = "--progress-bar" if sys.stderr.isatty() else "--silent"
            # 网络中途断开时，curl 在同一个临时文件上从头重试，最多两次。
            mime = subprocess.check_output([
                "curl", "-q", "-fSL", progress, "--proto", "=https", "--connect-timeout", "25",
                "--speed-limit", "1", "--speed-time", "180", "--retry", "2", "--retry-all-errors",
                "-o", stage / name, "-w", "%{content_type}", url,
            ], text=True)
            if "html" in mime.lower():
                raise ValueError(f"{name} 返回网页，请检查来源或用 --from-dir。")
        CHECKS[group](stage)
        subprocess.run(["mv", "-nT", stage, target], check=True)
        if stage.exists():
            raise FileExistsError(f"{target} 已存在，未覆盖。")
    print(f"PASS  {group}  原件已保存到 {target}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("group", choices=CHECKS)
    parser.add_argument("--from-dir", type=Path, help="从这一组的原件目录导入，不联网")
    args = parser.parse_args()
    try:
        download(args.group, args.from_dir)
    except subprocess.CalledProcessError as error:
        raise SystemExit(f"FAIL  {args.group}  {error.cmd[0]} 退出码 {error.returncode}")
    except ARCHIVE_ERRORS as error:
        raise SystemExit(f"FAIL  {args.group}  {error}")
