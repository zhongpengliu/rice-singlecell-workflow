# 统一 regulon 标识：保留完整 ID，不通过改名删除 TF 成员。


def summarize(name, tf, genes):
    g = sorted(set(genes))
    return {
        "regulon": name,
        "TF": tf,
        "n_members": len(g),
        "n_nonself_targets": len(set(g) - {tf}),
        "contains_TF": tf in g,
        "target_genes": ",".join(g),
    }


def retained_members(genes, universe):
    return sorted(set(genes) & set(universe))
