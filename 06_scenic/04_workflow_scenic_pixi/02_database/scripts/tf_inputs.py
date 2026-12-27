"""第 17 步共用输入。读取第 16 步注释、各来源原编号和对照证据，不选定最终基因。"""
import csv
import gzip
import io
import re
import zipfile
from collections import Counter, defaultdict
from typing import NamedTuple

from msu7_inputs import DATABASE, ERRORS, GENE_COLUMNS, RAW, TRANSCRIPT_COLUMNS, require

TABLES = RAW.parent / "tables"
ANNOTATION = DATABASE / "gene_annotation"
OUTPUT = DATABASE / "tf_mapping"
INPUT_ERRORS = ERRORS + (csv.Error, zipfile.BadZipFile)
RAP = r"\bOs\d{2}g\d{7}\b"
MSU = r"\bLOC_Os\d{2}g\d{5}\b"


class Record(NamedTuple):
    source: str
    record_id: str
    source_tf_id: str
    tf_name: str = "."
    family: str = "."
    cisbp_status: str = "."
    jaspar_matrix: str = "."
    uniprot_id: str = "."
    protein_status: str = "."
    rap_id: str = "."
    reported_msu_id: str = "."


MAP_HEADER = (*Record._fields, "method", "status", "gene_id", "candidate_gene_ids")
RAP_HEADER = ("rap_id rap_msu_state rap_msu_models riceid_models oryzabase_genes uniprot_genes "
              "chrom start_1based end_1based strand candidate_gene_ids overlapping_gene_ids status gene_id").split()
GENE_HEADER = ("gene_id is_planttfdb planttfdb_families planttfdb_transcripts cisbp_tf_ids "
               "jaspar_matrices dap_sources representative_transcript_id te_transcript_count transcript_count").split()


def joined(items):
    return "|".join(sorted(set(items))) or "."


def rows(path, columns=None):
    with (gzip.open(path, "rt") if path.suffix == ".gz" else path.open(newline="")) as f:
        reader = csv.DictReader(f, delimiter="\t")
        if columns:
            require(reader.fieldnames == columns, f"{path.name} 表头不符。")
        for r in reader:
            require(None not in r and None not in r.values(), f"{path.name} 第 {reader.line_num} 行列数异常。")
            yield r


def annotation():
    genes, parents = {}, {}
    for r in rows(ANNOTATION / "genes.tsv", GENE_COLUMNS):
        require(r["gene_id"] not in genes, f"基因重复 {r['gene_id']}")
        genes[r["gene_id"]] = r
    te, reps = Counter(), {}
    for r in rows(ANNOTATION / "transcripts.tsv", TRANSCRIPT_COLUMNS):
        tid, gid = r["transcript_id"], r["gene_id"]
        require(tid not in parents and gid in genes, f"转录本重复或归属异常 {tid}")
        parents[tid] = gid
        te[gid] += int(r["is_te_related"])
        if r["is_representative"] == "1":
            require(gid not in reps, f"代表转录本重复 {gid}")
            reps[gid] = tid
    counts = Counter(parents.values())
    require(len(genes) == 55986 and len(parents) == 66338, "请先复检第 16 步的基因与转录本。")
    for gid, g in genes.items():
        require((counts[gid], te[gid], reps.get(gid, ".")) ==
                (int(g["transcript_count"]), int(g["te_transcript_count"]), g["representative_transcript_id"]),
                f"第 16 步转录本统计不符 {gid}")
    return genes, parents


def cisbp_records(proteins, names):
    # 第 6 列是 TF 的 DBID，第 14 列是 motif 的 DBID。按 TF_ID 合并，保留所有 D/I/N 标签。
    factors, labels = {}, defaultdict(set)
    with (RAW / "cisbp/TF_Information_all_motifs_plus.txt").open() as f:
        reader = csv.reader(f, delimiter="\t")
        head = next(reader, [])
        require(head[:10] == "TF_ID Family_ID TSource_ID Motif_ID MSource_ID DBID TF_Name TF_Species TF_Status Family_Name".split()
                and head[13] == "DBID" and len(head) == 28, "请核对 CIS-BP 两个 DBID 的列位置。")
        for r in reader:
            key = r[0]
            require(len(r) == 28 and key.endswith("_3.10") and r[7] == "Oryza_sativa" and r[8] in {"D", "I", "N"},
                    f"CIS-BP 版本、物种或标签异常 {key}")
            info = r[5], r[6], r[9]
            require(factors.setdefault(key, info) == info, f"CIS-BP 同一 TF 的编号、名称或家族冲突 {key}")
            labels[key].add(r[8])
    require(reader.line_num == 14696 and len({v[0] for v in factors.values()}) == 1537, "请核对 CIS-BP 3.10 表。")
    for key, (raw_id, name, family) in factors.items():
        rec = Record("CIS-BP", key, raw_id, name, family, joined(labels[key]))
        if re.fullmatch(r"OS\d{2}G\d{7}", raw_id):
            yield rec._replace(rap_id=f"Os{raw_id[2:4]}g{raw_id[5:]}")
        elif re.fullmatch(MSU, raw_id):
            yield rec._replace(reported_msu_id=raw_id)
        elif raw_id in names:
            uid = names[raw_id]
            yield protein_record(rec, uid, "reference", proteins[uid])
        else:
            yield rec


def protein_record(rec, uid, status, locus):
    raps, msu = re.findall(RAP, locus), re.findall(MSU, locus)
    require(len(raps) <= 1 and len(msu) <= 1, f"蛋白的基因座字段变化，请复核 {uid}")
    return rec._replace(uniprot_id=uid, protein_status=status, rap_id=next(iter(raps), "."),
                        reported_msu_id=next(iter(msu), "."))


def jaspar_records(proteins):
    refs = {}
    for r in rows(TABLES / "11_jaspar_ids.tsv"):
        uid, status = r["uniprot_id"], r["status"]
        locus = ""
        if status == "reference":
            locus = proteins[uid]
        elif status == "deleted":
            version = r["unisave_version"]
            text = (RAW / f"jaspar_ids/{uid}.v{version}.txt").read_text()
            require(f"AC   {uid};" in text and f"entry version {version}." in text, f"UniSave 版本不符 {uid}")
            locus = " ".join(line for line in text.splitlines() if line.startswith("GN   OrderedLocusNames="))
        else:
            require(status == "outside" and r["tax_id"] in {"3702", "39946"}, f"蛋白归属不明 {uid}")
        for mid, name in zip(r["matrix_ids"].split(","), r["jaspar_tf_names"].split(","), strict=True):
            require(mid not in refs, f"重复的 JASPAR 编号 {mid}")
            rec = Record("JASPAR", mid, uid, name, jaspar_matrix=mid)
            refs[mid] = protein_record(rec, uid, status, locus)

    core = {r["matrix_id"]: r for r in rows(TABLES / "08_jaspar_core.tsv")}
    require(core.keys() == refs.keys(), "第 08、11 步的 JASPAR 清单不符。")
    for mid, r in core.items():
        require((r["tf_name"], r["uniprot_id"]) == (refs[mid].tf_name, refs[mid].uniprot_id),
                f"第 08、11 步的名称或蛋白不符 {mid}")
    return refs


def dap_records(jaspar, wrky):
    # 本步只读样本清单。对照和冷响应论文沿用的 3 份旧数据不作为新 TF 记录。
    for r in rows(TABLES / "09_GSE299004_samples.tsv"):
        require(r["genotype"] == "Nipponbare" and r["tf_source_species"] == "Oryza_sativa_Nipponbare", r["gsm"])
        yield Record("GSE299004", r["gsm"], r["tf_transcript_id"], family=r["tf_family"])
    for r in rows(TABLES / "12_GSE266156_samples.tsv"):
        if r["role"] == "experiment":
            require(r["protein"] == "OsWRKY11-Halo" and r["dna_cultivar"] == "Nipponbare", r["gsm"])
            yield Record("GSE266156", r["gsm"], r["protein"], "OsWRKY11", rap_id=wrky)
    for r in rows(TABLES / "13_GSE207402_samples.tsv"):
        if r["role"] == "experiment":
            ref = jaspar[r["jaspar_matrix"]]
            require(r["protein"].lower() == ref.tf_name.lower() and r["dna_cultivar"] == "Nipponbare", r["gsm"])
            yield ref._replace(source="GSE207402", record_id=r["gsm"], source_tf_id=r["protein"], tf_name=r["protein"])
    for r in rows(TABLES / "14_rice_cold_regulome.tsv"):
        if r["paper_source"] == "this_study":
            require(r["dna_cultivar"] == "Nipponbare" and r["peak_file"] != ".", r["gene_id"])
            yield Record("Cold", r["gene_id"], r["gene_id"], r["tf_symbol"], r["tf_family"],
                         reported_msu_id=r["gene_id"])


def source_records():
    # 每行只含一个明确 RAP 编号时，才把该行的 MSU 编号列为候选。不同 RAP 不交叉配对。
    proteins, names = {}, {}
    up, traits = defaultdict(set), defaultdict(set)
    for r in rows(RAW / "uniprot/UP000059680.tsv.gz"):
        locus = r["Gene Names (ordered locus)"]
        require(r["Organism (ID)"] == "39947" and "UP000059680:" in r["Proteomes"], r["Entry"])
        proteins[r["Entry"]] = locus
        names[r["Entry Name"]] = r["Entry"]
        keys = set(re.findall(RAP, locus))
        if len(keys) == 1:
            up[keys.pop()].update(re.findall(MSU, locus))
    require(len(proteins) == len(names) == 48896, "请核对第 11 步日本晴参考蛋白组。")

    symbols = []
    for r in rows(RAW / "oryzabase/OryzabaseGeneListAll.tsv"):
        keys = set(re.findall(RAP, r["RAP ID"]))
        if len(keys) == 1:
            traits[next(iter(keys))].update(re.findall(MSU, r["MSU ID"]))
        if "OsWRKY11" in {s.strip() for s in r["Gene symbol synonym(s)"].split(",")}:
            symbols.append(r["RAP ID"])
    require(symbols == ["Os01g0626400"] and traits[symbols[0]] == {"LOC_Os01g43650"},
            "OsWRKY11 的符号或编号发生变化，请人工核对。")

    records = []
    for r in rows(RAW / "planttfdb/Osj_TF_list.txt.gz", ["TF_ID", "Gene_ID", "Family"]):
        records.append(Record("PlantTFDB", r["TF_ID"], r["TF_ID"], family=r["Family"], reported_msu_id=r["Gene_ID"]))
    require(len({r.reported_msu_id for r in records}) == 1862 and len({r.family for r in records}) == 56,
            "请核对 PlantTFDB Osj 基因数与家族数。")
    records.extend(cisbp_records(proteins, names))
    jaspar = jaspar_records(proteins)
    records.extend(jaspar.values())
    records.extend(dap_records(jaspar, symbols[0]))
    counts = {"PlantTFDB": 2408, "CIS-BP": 1537, "JASPAR": 22, "GSE299004": 56,
              "GSE266156": 2, "GSE207402": 3, "Cold": 20}
    require(Counter(r.source for r in records) == counts and
            len({(r.source, r.record_id) for r in records}) == len(records), "TF 来源数量异常或编号重复。")
    return sorted(records), traits, up


def rap_evidence(records, traits, up):
    # 只取本步涉及的 RAP 编号。保留历史表的全部模型，包括现已缺失的编号。
    needed = {r.rap_id for r in records} - {"."}
    historical, riceid, spans = {}, defaultdict(set), {}
    with gzip.open(RAW / "rap_msu/RAP-MSU.txt.gz", "rt") as f:
        for key, text in csv.reader(f, delimiter="\t"):
            require(key not in historical, f"RAP–MSU 重复行 {key}")
            historical[key] = {t.strip() for t in text.split(",") if t.strip()}
    require(len(historical) == 44755, "请核对第 08 步 RAP–MSU 表。")
    with zipfile.ZipFile(RAW / "oryzabase/RiceID_IRGSP1.0.zip") as z:
        with io.TextIOWrapper(z.open("rice_id_20140620174522.txt")) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["rapLocus"] in needed and r["tigrId"]:
                    riceid[r["rapLocus"]].add(r["tigrId"])

    with gzip.open(RAW / "rap_ensembl/Oryza_sativa.IRGSP-1.0.63.gff3.gz", "rt") as f:
        for line in f:
            if "\tgene\t" not in line:
                continue
            chrom, source, kind, start, end, _, strand, _, text = line.rstrip().split("\t")
            if kind != "gene" or source != "RAP2022-09-01":
                continue
            attrs = dict(t.split("=", 1) for t in text.split(";") if "=" in t)
            key = attrs["gene_id"]
            require(key not in spans and 0 < int(start) <= int(end) and strand in {"+", "-"}, f"RAP 区间异常 {key}")
            spans[key] = ("Chr" + chrom, start, end, strand)
            if key == "Os01g0626400":
                require(attrs["Name"] == "WRKY11", "RAP 中的 WRKY11 名称异常。")
    require(len(spans) == 35695, "请核对第 11 步 Ensembl Plants 63 的 RAP 注释。")
    for key in sorted(needed):
        state = "absent" if key not in historical else "listed" if historical[key] else "blank"
        models = historical.get(key, set())
        require(all(re.fullmatch(r"LOC_Os\d{2}g\d{5}\.\d+", t) for t in models | riceid[key]),
                f"{key} 的 MSU 历史模型格式不符。")
        yield key, state, models, riceid[key], traits[key], up[key], spans.get(key, (".",) * 4)
