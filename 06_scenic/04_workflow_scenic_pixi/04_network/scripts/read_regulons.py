"""供 AUCell 和 regulon 导出共用。解析本项目已通过复检的正调控 ctx TSV。"""
from ast import literal_eval
from math import isfinite

import pandas as pd
from pyscenic.transform import df2regulons


def parse_context(value):
    if not value.startswith("frozenset(") or not value.endswith(")"):
        raise ValueError("Context 不是 pySCENIC 的集合。")
    labels = literal_eval(value[10:-1])
    if not isinstance(labels, set) or "activating" not in labels or "repressing" in labels:
        raise ValueError("只支持第 32 步的正调控模块。")
    return frozenset(labels)


def parse_targets(value):
    pairs = literal_eval(value)
    if (not isinstance(pairs, list) or not pairs or len(dict(pairs)) != len(pairs)
            or any(not isinstance(g, str) or not g.strip() or not isfinite(w) or w <= 0 for g, w in pairs)):
        raise ValueError("TargetGenes 为空、重复或有异常权重。")
    return pairs


def read_regulons(path):
    # 将集合和靶基因按字面量读取，再调用原版按 TF 合并的函数。
    df = pd.read_csv(path, sep="\t", index_col=[0, 1], header=[0, 1], skipinitialspace=True)
    if df.empty or df.index.names != ["TF", "MotifID"]:
        raise ValueError("需要带三行表头的 ctx TSV。")
    df["Enrichment", "Context"] = df["Enrichment", "Context"].map(parse_context)
    df["Enrichment", "TargetGenes"] = df["Enrichment", "TargetGenes"].map(parse_targets)
    return df2regulons(df)
