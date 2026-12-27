"""第 24 步只读复检。默认检查名单和覆盖率，加 --ctx original 或 --ctx aligned 复算相应测试。"""
import argparse
import csv
import math
from ast import literal_eval
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pyarrow.feather as feather

DB = Path(__file__).resolve().parents[1]
LIB = DB / "cistarget_filtered"
RANKING = LIB / "MSU7_TSS_up2000_down500.variable.genes_vs_motifs.rankings.feather"
OUT = DB / "database_validation"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def compare(path, expected):
    with path.open() as f:
        actual = list(csv.reader(f, delimiter="\t"))
    require(len(actual) == len(expected), f"{path.name} 行数不符")
    for number, (left, right) in enumerate(zip(actual, expected), 1):
        require(left == list(map(str, right)), f"{path.name} 第 {number} 行与上游数据不符")


def check_lists():
    # 不调用处理脚本。从第 20 步全部决策和第 23 步排除记录独立还原两张注释表。
    genes = rows(DB / "tf_mapping/tf_genes.tsv")
    ids = {r["gene_id"] for r in genes}
    plant = {r["gene_id"] for r in genes if r["is_planttfdb"] == "1"}
    require(len(ids) == len(genes) == 2072 and len(plant) == 1862, "第 17 步基因数不符")
    compare(DB / "tf_mapping/planttfdb_tfs.txt", [[g] for g in sorted(plant)])
    decisions = rows(DB / "motif_selection/pair_decisions.tsv")
    keys = {(r["motif_id"], r["gene_id"]) for r in decisions}
    pairs = rows(DB / "motifs/tf_motif_pairs.tsv")
    require(len(keys) == len(decisions) == len(pairs) == 10569 and
            keys == {(r["motif_id"], r["gene_id"]) for r in pairs}, "第 19、20 步配对不一致")
    excluded = rows(LIB / "excluded_motifs.tsv")
    require(excluded == [{"motif_id": "CISBP_M08183_3_10", "reason": "all_zero"}], "排除清单不符")
    header = ["#motif_id", "gene_name", "motif_similarity_qvalue", "orthologous_identity", "description"]
    main, lab = [header], [header]
    before, selected = Counter(), Counter()
    grades, motifs = defaultdict(Counter), defaultdict(set)
    descriptions = {}
    for row in decisions:
        g, m, level = row["gene_id"], row["motif_id"], row["grade"]
        require(g in ids and row["decision"] in ("keep", "exclude"), f"决策记录异常 {g} {m}")
        before[g] += 1
        if row["decision"] == "exclude":
            continue
        selected[g] += 1
        if m == excluded[0]["motif_id"]:
            continue
        grades[g][level] += 1
        motifs[g].add(m)
        desc = (f"grade={level} basis={row['evidence_basis']} sources={row['sources']} "
                f"evidence={row['evidence_types']} metrics=compatibility_only")
        descriptions[g, m] = desc
        main.append([m, g, "0.0", "1.0", desc])
        if level in ("A", "B"):
            lab.append(main[-1])
    kept = [[r[k] for k in ("motif_id", "gene_id", "grade", "evidence_basis", "is_planttfdb")]
            for r in decisions if r["decision"] == "keep"]
    compare(DB / "motif_selection/selected_pairs.tsv",
            [["motif_id", "gene_id", "grade", "evidence_basis", "is_planttfdb"], *kept])
    totals = sum(grades.values(), Counter())
    require(len(kept) == 9873 and totals == {"A": 3, "B": 52, "C": 9811},
            "第 20、23 步配对数或等级不符")
    compare(LIB / "motif_annotations.tbl", main)
    compare(LIB / "motif_annotations_experimental.tbl", lab)
    matrix_ids = feather.read_table(RANKING, columns=["motifs"])["motifs"].to_pylist()
    require(len(matrix_ids) == 1330 and matrix_ids == sorted(set().union(*motifs.values())),
            "数据库与注释的 motif 编号不一致")
    annotated = {g for g, m in descriptions}
    experimental = {r[1] for r in lab[1:]}
    require(len(annotated) == 771 and len(experimental) == 28, "TF 名单数量不符")
    compare(OUT / "annotated_tfs.txt", [[g] for g in sorted(annotated)])
    compare(OUT / "experimental_tfs.txt", [[g] for g in sorted(experimental)])

    # 每个基因只计一次。组之间有重叠，不把 DAP-seq 分组加到总数中。
    groups = {"all": ids, "PlantTFDB": plant, "outside_PlantTFDB": ids - plant, "DAP_all": set()}
    detail = ["gene_id is_planttfdb planttfdb_families dap_sources pairs_19 pairs_20 "
              "A_pairs B_pairs C_pairs motifs status".split()]
    status = {}
    for row in sorted(genes, key=lambda r: r["gene_id"]):
        g, source = row["gene_id"], row["dap_sources"]
        if source != ".":
            groups["DAP_all"].add(g)
            groups.setdefault(source, set()).add(g)
        if g in annotated:
            status[g] = min(grades[g])
        elif not before[g]:
            status[g] = "no_pair_19"
        else:
            status[g] = "removed_23" if selected[g] else "excluded_20"
        detail.append([g, int(g in plant), row["planttfdb_families"], source, before[g], selected[g],
                       grades[g]["A"], grades[g]["B"], grades[g]["C"], len(motifs[g]), status[g]])
    compare(OUT / "tf_coverage.tsv", detail)
    summary = ["group candidates annotated coverage_pct experimental indirect_only no_pair_19 "
               "excluded_20 removed_23 motifs pairs A_pairs B_pairs C_pairs".split()]
    for name in ["all", "PlantTFDB", "outside_PlantTFDB", "DAP_all",
                 "Cold", "GSE207402", "GSE266156", "GSE299004"]:
        group = groups[name]
        hits = group & annotated
        types = Counter(status[g] for g in group)
        counts = [sum(grades[g][k] for g in group) for k in "ABC"]
        unique = set().union(*(motifs[g] for g in group))
        summary.append([name, len(group), len(hits), f"{100 * len(hits) / len(group):.2f}",
                        len(group & experimental), len(hits - experimental), types["no_pair_19"],
                        types["excluded_20"], types["removed_23"], len(unique), sum(counts), *counts])
    require(len(plant & annotated) == 769 and len(groups["DAP_all"] & annotated) == 44,
            "PlantTFDB 或 DAP-seq 的覆盖数量不符")
    compare(OUT / "database_summary.tsv", summary)
    print(f"已核对 {len(genes):,} 行、{len(summary)-1} 组，主表 {len(annotated)} 个 TF，实验来源 {len(experimental)} 个。")
    return descriptions


def expected_scores(ranks, genes, motif):
    # 31 个成员含 TF 本身，均为等权。直接按每个排名在积分区间内的贡献重算 AUC 和 NES。
    matrix = ranks[genes].to_numpy()
    i = ranks.index.get_loc(motif)
    limit = round(0.05 * ranks.shape[1])
    auc = np.maximum(limit - 1 - matrix, 0).sum(axis=1) / (limit * len(genes))
    nes = (auc[i] - auc.mean()) / auc.std()
    require(nes >= 3.0, f"{motif} 的模拟阳性未富集")

    # 用每一行前 5,000 名的累计命中数重建曲线，按矩阵编号定位，绝不靠注释表的行号。
    counts = np.zeros((len(matrix), 5001), dtype=np.int32)
    np.add.at(counts, (np.arange(len(matrix))[:, None], np.minimum(matrix, 5000)), 1)
    curves = counts[:, :5000].cumsum(axis=1)
    baseline = curves.mean(axis=0) + 2 * curves.std(axis=0)
    peak = int(np.argmax(curves[i] - baseline))
    targets = [(genes[j], 1.0) for j in np.argsort(matrix[i]) if matrix[i, j] <= peak]
    return auc[i], nes, peak, targets


def check_inputs(folder, annotations):
    # 独立预设对照。A、B 在两表中都有，C 只在主表中，阴性在两表均无。
    tests = [
        ("LOC_Os05g41070", "CISBP_M00023_3_10", "A"),
        ("LOC_Os03g25430", "CISBP_M02584_3_10", "B"),
        ("LOC_Os07g44200", "CISBP_M02584_3_10", "C"),
        ("LOC_Os10g41130", "CISBP_M07530_3_10", "C"),
        ("LOC_Os07g04670", "JASPAR_MA2501_1", "B"),
        ("LOC_Os03g04070", "CISBP_M00023_3_10", "-")]
    ranks = feather.read_table(RANKING, use_threads=False).to_pandas().set_index("motifs")
    require(ranks.shape == (1330, 55986) and ranks.columns.is_unique, "正式排名库维度不符")
    controls = {tf for tf, motif, level in tests}
    require(controls <= set(ranks.columns), "排名库缺少测试基因")
    edges = [["TF", "target", "importance"]]
    expected = {}
    for tf, motif, level in tests:
        order = np.argsort(ranks.loc[motif].to_numpy())
        targets = [g for g in ranks.columns[order] if g not in controls][:30]
        edges.extend([[tf, g, "1.0"] for g in targets])
        if level == "-":
            require(not any(g == tf for g, m in annotations), f"阴性对照 {tf} 意外具有注释")
            continue
        require(annotations[tf, motif].startswith("grade=" + level + " "), f"对照等级异常 {tf}")
        expected[tf, motif] = expected_scores(ranks, targets + [tf], motif)
    compare(folder / "simulated_edges.tsv", edges)
    genes = sorted(controls | {line[1] for line in edges[1:]})
    with (folder / "simulated_expression.csv").open() as f:
        expr = list(csv.reader(f))
    require(expr[0] == ["cell", *genes] and len(expr) == 21, "模拟表达矩阵表头或行数不符")
    for i, row in enumerate(expr[1:], 1):
        values = 5 * i + np.arange(1, len(genes) + 1) * i % 7
        require(row == [f"sim{i:02d}", *map(str, values)], f"模拟细胞 {i} 不符")
    return expected


def check_result(path, expected, annotations):
    # 同一配对有 4 种建模块规则。检查全部记录，允许行顺序和集合内的顺序不同。
    contexts = {"top50", "top5perTarget", "top10perTarget", "top50perTarget"}
    remaining = {(tf, m, rule) for tf, m in expected for rule in contexts}
    fields = "AUC NES MotifSimilarityQvalue OrthologousIdentity Annotation Context TargetGenes RankAtMax"
    errors = []
    with path.open() as f:
        data = csv.reader(f, delimiter="\t")
        require(next(data) == ["", ""] + ["Enrichment"] * 8
                and next(data) == ["", ""] + fields.split()
                and next(data) == ["TF", "MotifID"] + [""] * 8, f"{path.name} 表头不符")
        for tf, motif, auc, nes, q, identity, desc, ctx, targets, peak in data:
            key = (tf, motif)
            require(key in expected and desc == annotations[key], f"{path.name} 注释不符 {key}")
            context = literal_eval(ctx.removeprefix("frozenset(").removesuffix(")"))
            rule = context - {RANKING.stem, "activating"}
            require(len(context) == 3 and len(rule) == 1, f"{key} 数据库或模块不符")
            item = (tf, motif, next(iter(rule)))
            require(item in remaining, f"重复或多余的模块 {item}")
            remaining.remove(item)
            a, n, k, members = expected[key]
            require(float(q) == 0 and float(identity) == 1 and math.isclose(float(auc), a)
                    and math.isclose(float(nes), n), f"{key} AUC、NES 或注释兼容值不符")
            if int(peak) != k or literal_eval(targets) != members:
                errors.append(f"{tf}/{motif} RankAtMax={peak}，预期 {k}")
    require(not remaining, f"{path.name} 缺少 {len(remaining)} 个模块")
    print(f"{path.name}  {len(expected)} 个配对，{4*len(expected)} 行，靶基因或峰值位置不符 {len(errors)} 行。")
    return errors


def check_ctx(mode, annotations):
    folder = OUT / "ctx_test" / mode
    expected = check_inputs(folder, annotations)
    lab = {k: v for k, v in expected.items() if not annotations[k].startswith("grade=C ")}
    errors = check_result(folder / "ctx_main.tsv", expected, annotations)
    errors += check_result(folder / "ctx_experimental.tsv", lab, annotations)
    if errors:
        raise ValueError(f"{mode} 共 {len(errors)} 行不符，禁止用于下游。示例 {errors[0]}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ctx", choices=["original", "aligned"], help="同时复检指定模式的模拟测试")
    args = parser.parse_args()
    try:
        annotations = check_lists()
        if args.ctx:
            check_ctx(args.ctx, annotations)
        print("PASS  24  " + (f"名单、覆盖率和 {args.ctx} 模式的 ctx 测试。" if args.ctx else "仅名单和覆盖率。"))
    except (OSError, ValueError, KeyError, TypeError, IndexError, SyntaxError, StopIteration) as error:
        raise SystemExit(f"FAIL  24  {error}")
