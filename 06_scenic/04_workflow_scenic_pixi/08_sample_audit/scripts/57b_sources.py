"""57B 从论文、GEO 和 SRA 核对样本及单细胞数。先完成同名 57A。"""
import gzip
import re
import sys
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile
import pandas as pd

if len(sys.argv) != 3 or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", sys.argv[2]):
    sys.exit("用法  57b_sources.py 上游根目录 运行名")
atlas, run = Path(sys.argv[1]), sys.argv[2]
base = Path("08_sample_audit")
out = base / "sources" / run
if out.exists() or out.is_symlink():
    sys.exit(f"{out} 已存在，停止。")


def require(test, message):
    if not test:
        raise ValueError(message)


def paper_cells(path):
    # 原版补充表 1 的独立数值和标签。只取已发表的单元格，不求公式值。
    with ZipFile(path) as z:
        strings = ET.fromstring(z.read("xl/sharedStrings.xml"))
        labels = ["".join(t.text or "" for t in item.findall(".//{*}t")) for item in strings]
        sheet = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
    data = {}
    for c in sheet.iterfind(".//{*}c"):
        v = c.findtext("{*}v")
        if v not in (None, "") and c.find("{*}f") is None:
            data[c.get("r")] = labels[int(v)] if c.get("t") == "s" else v
    require(data["E2"] == "Number of cells" and data["F2"] == "UMIs" and
            data["C24"] == "Frequency", "补充表 1 版式不符")
    return data


def geo_libraries(path):
    # 每个 GSM 一行。标题末尾的 Rep 编号对应本器官内的样本。
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        content = handle.read()
    require("!Series_geo_accession = GSE232863\n" in content, "GEO 系列错误")
    rows = []
    for block in content.split("^SAMPLE = ")[1:]:
        gsm = block.splitlines()[0]
        title = re.search(r"!Sample_title = (.+)", block)[1]
        assay, organ, rep = re.fullmatch(r"Rice-sc(RNA|ATAC)-(.+)-(Rep[12])", title).groups()
        organ = organ.replace("-", "_")
        info = dict(re.findall(r"!Sample_characteristics_ch1 = ([^:\n]+): (.+)", block))
        srx, = re.findall(r"!Sample_relation = SRA: .*?(SRX\d+)", block)
        samn, = re.findall(r"!Sample_relation = BioSample: .*?(SAMN\d+)", block)
        require(f"!Sample_library_strategy = {assay}-Seq\n".lower() in block.lower(),
                f"{gsm} 测序类型不符")
        rows.append(dict(sample=organ+"_"+rep, organ=organ, replicate=rep, assay=assay,
                         GSM=gsm, SRX=srx, BioSample=samn, tissue=info["tissue"],
                         stage=info.get("Stage", ""), genotype=info["genotype"],
                         treatment=info["treatment"]))
    return pd.DataFrame(rows)


mapping = pd.read_csv(base / "tables/organ_map.tsv", sep="\t")
source = pd.read_csv(base / "author" / run / "samples.tsv", sep="\t").set_index("sample", verify_integrity=True)
libs = geo_libraries(base / "inputs/GSE232863_family.soft.gz")
runs = pd.read_csv(atlas / "SraRunTable.csv", dtype=str, keep_default_na=False)
require(len(runs)==129 and runs.Run.is_unique and runs.BioProject.eq("PRJNA974167").all(),
        "SRA 运行号缺失、重复或项目不符")
require(len(libs)==44 and libs.GSM.is_unique and libs.SRX.is_unique and
        not libs.duplicated(["sample","assay"]).any(), "GSM 或样本配对重复")
require(set(runs.Experiment)==set(libs.SRX), "GEO 和运行表覆盖范围不同")
for i, row in libs.iterrows():
    r = runs[runs.Experiment == row.SRX]
    for key, val in [("Library Name",row.GSM),("BioSample",row.BioSample),("tissue",row.tissue),
                     ("genotype",row.genotype),("stage",row.stage),("treatment",row.treatment),
                     ("Assay Type",row.assay+"-Seq")]:
        require(r[key].str.lower().eq(val.lower()).all(), f"{row.GSM} {key} 核对失败")
    libs.at[i,"SRRs"] = ",".join(sorted(r.Run))
libs["n_runs"] = libs.SRRs.str.count(",") + 1
libs["scope"] = libs.organ.isin(mapping.organ).map({True:"atlas", False:"extra_stage"})
extra = libs[libs.scope=="extra_stage"]
require(set(extra.organ)=={"Spikelet_s3","Spikelet_s4","Spikelet_s6"} and len(extra)==12,
        "额外发育时期的范围有变化")
for name, g in libs.groupby("sample"):
    require(len(g)==2 and set(g.assay)=={"RNA","ATAC"} and g.genotype.eq("Nipponbare").all() and
            all(g[key].nunique()==1 for key in ["tissue","stage","treatment"]), name)
library = libs.set_index(["sample","assay"])

# 只将主图谱 8 个器官与已发表的 Singlet 行比较。单列双细胞，不再扣一次。
table = paper_cells(atlas / "table/2024-03-04957E-s3/Supplementary_Table_1.xlsx")
samples, organs = [], []
for j, row in enumerate(mapping.itertuples()):
    i = j + 3
    require(table[f"A{i}"]==row.paper_organ and int(table[f"E{i}"])==row.fig1b_cells,
            f"图 1b 与补充表的器官不符  {row.organ}")
    for num in (1,2):
        rep = f"Rep{num}"
        name = row.organ+"_"+rep
        sr = source.loc[name]
        require(sr.author_sample == getattr(row,rep) and sr.author_tissue==row.author_tissue, name)
        first = 25 + 4*j + 2*(num-1)
        for k, label in enumerate(["Doublet","Singlet"], first):
            require(table[f"A{k}"]==f"{row.paper_organ} rep.{num}" and table[f"B{k}"]==label,
                    f"补充表第 {k} 行不符")
        singlet = int(table[f"C{first+1}"])
        rna, atac = library.loc[(name,"RNA")], library.loc[(name,"ATAC")]
        samples.append(dict(sample=name, organ=row.organ, replicate=rep, author_sample=sr.author_sample,
                            stage=rna.stage, RNA_GSM=rna.GSM, ATAC_GSM=atac.GSM,
                            doublets=int(table[f"C{first}"]), paper_singlets=singlet,
                            author_cells=sr.author_cells, paper_minus_author=singlet-sr.author_cells,
                            author_RNA_UMI=sr.author_RNA_UMI))
    pair = samples[-2:]
    require(sum(s["paper_singlets"] for s in pair)==row.fig1b_cells, row.organ)
    count = sum(s["author_cells"] for s in pair)
    umi = sum(s["author_RNA_UMI"] for s in pair)
    organs.append(dict(organ=row.organ, paper_cells=row.fig1b_cells, author_cells=count,
                       paper_minus_author=row.fig1b_cells-count, paper_UMI=int(table[f"F{i}"]),
                       author_RNA_UMI=umi, paper_minus_author_UMI=int(table[f"F{i}"])-umi))
samples = pd.DataFrame(samples)
organs = pd.DataFrame(organs)
require(set(source.index)==set(samples["sample"]) and len(samples)==16, "样本范围不一致")
out.mkdir(parents=True)
for name, df in [("libraries",libs),("samples",samples),("organs",organs)]:
    df.to_csv(out / (name+".tsv"), sep="\t", index=False, mode="x")
print(organs.to_string(index=False))
print("PASS  57B  GEO",len(libs),"SRA",len(runs),"samples",len(samples),
      "差额见 samples.tsv，正值表示论文计数较多。")
