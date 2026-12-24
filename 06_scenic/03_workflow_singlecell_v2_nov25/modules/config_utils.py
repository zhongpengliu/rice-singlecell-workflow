# 配置解析与路径隔离：区分原始输入、上游产物和新工程可写输出。
# 科学参数及其检查条件保持不变；此处不运行数据分析。

"""V2 path resolution; scientific stages must use workflow.py, never direct scripts."""

import argparse, json, sys, os
from pathlib import Path
import yaml

PRODUCTS = {
    'tss_fasta': ('tss', 'Rice_gene_tss.fasta'),
    'combined_reference': ('combined_final', ''),
    'rankings': ('rankings', 'RiceCombined.genes_vs_motifs.rankings.feather'),
    'metacell_loom': ('metacells', '00-2.mc_mat_for_step1.loom'),
    'grn_tf_list': ('metacells', 'Rice_expressed_TFs.txt'),
    'grn_adjacencies': ('grn', '01_GRNBoost2_adjacencies.tsv'),
    'ctx_regulons': ('ctx', '02_ctx_regulons.tsv'),
    'auc': ('aucell', '03_metacells_regulon_AUC.csv'),
    'metadata': ('metacells', '00-1.mc.metadata.csv'),
    'summary': ('summary', '04_regulon_summary.tsv'),
    'pairs': ('summary', '04_regulon_TF_target_pairs.tsv'),
}


def contained(root, value):
    p = Path(value).resolve()
    if p != root and root not in p.parents:
        raise ValueError('Write path outside project: ' + str(p))
    return p


def read_yaml(path):
    path = Path(path).resolve()
    c = yaml.safe_load(path.read_text())
    root = Path(c['project_root']).resolve()
    if c.get('schema_version') != 2 or root.name != 'workflow_singlecell_v2':
        raise ValueError('V2 schema/project required')
    if '/public/share/Work' in str(root):
        raise ValueError('Not physical HOME')
    c['project_root'] = str(root)
    result = contained(root, root / c['result_dir'])
    for k, s in c['outputs'].items():
        if Path(s).is_absolute() or '..' in Path(s).parts:
            raise ValueError('Relative outputs only')
        c['outputs'][k] = str(contained(root, result / s))
    if len(set(c['outputs'].values())) != len(c['outputs']):
        raise ValueError('Duplicate output dirs')
    for p in c['runtime'].values():
        contained(root, root / p)
    reuse = c.get('reuse_inputs') or {}
    if reuse and not c.get('_runtime_transaction'):
        raise ValueError(
            'External reuse disabled: require reviewed provenance import; no silent reuse'
        )
    if c.get('_runtime_transaction'):
        for k, v in c.get('_runtime_outputs', {}).items():
            c['outputs'][k] = str(contained(root, v))
    for source in c.get('motif_sources', []):
        source['final_dir'] = c['outputs'][source['output_key']]
    for k, (o, f) in PRODUCTS.items():
        c['inputs'][k] = reuse.get(k, str(Path(c['outputs'][o]) / f))
    g = c['parameters']['grn']
    s = c['slurm']
    if (
        g['algorithm'] != 'GRNBoost2'
        or g['seed'] not in s['seeds_authorized']
        or s['seeds_authorized'] != [1]
    ):
        raise ValueError('Only approved seed1')
    if g.get('implementation') != 'arboreto_multiprocessing':
        raise ValueError('Only the selected arboreto multiprocessing implementation is current')
    stale = {'threads_per_worker', 'memory_per_worker', 'heartbeat_seconds'} & set(g)
    if stale:
        raise ValueError('Stale Dask-only GRN options: ' + ','.join(sorted(stale)))
    if type(g['workers']) is not int or g['workers'] < 1:
        raise ValueError('GRN workers must be a positive multiprocessing process count')
    # BLAS/OMP are capped to 1 in the 07 shell; no Dask workers×threads assumption.
    if g['workers'] > s['cpus']:
        raise ValueError('CPU over-allocation')
    if c['parameters']['combined']['merge_mode'] not in ['exact', 'tolerance']:
        raise ValueError('Unknown motif merge mode')
    if c['parameters']['metacells']['pca_mode'] != 'recompute_RNA_logCP10k':
        raise ValueError('Only explicit RNA PCA implemented')
    if (
        c['parameters']['metacells']['target_cells']
        < 2 * c['parameters']['metacells']['min_cells']
    ):
        raise ValueError('target_cells must be >=2 min_cells')
    a = c['parameters']['aucell']
    if not (
        a['noweights'] is True and a['normalize'] is False and 0 < a['auc_fraction'] < 1
    ):
        raise ValueError('Unified AUCell policy required')
    return c


def load_config():
    if os.environ.get("SCENIC_STAGE") != "1":
        raise RuntimeError("Use workflow.py; direct stages disabled")
    p = argparse.ArgumentParser()
    p.add_argument('--config', required=True)
    return read_yaml(p.parse_args().config)


def new_output_dir(path):
    if os.environ.get('SCENIC_STAGE') != '1':
        raise RuntimeError('Use workflow.py')
    p = Path(path)
    p.mkdir(parents=True, exist_ok=False)
    return p


if __name__ == '__main__':
    c = read_yaml(sys.argv[1])
    key = sys.argv[2]
    if key == '--json':
        print(json.dumps(c))
    elif key == '--check-cpus':
        step, n = sys.argv[3:]
        p = c['parameters']
        required = {
            'rankings': p['rankings']['threads'],
            'metacells': p['metacells']['cores'],
            'grn': p['grn']['workers'],
            'ctx': p['ctx']['workers'],
            'aucell': p['aucell']['workers'],
        }.get(step, 1)
        if required > int(n):
            sys.exit('CPU budget exceeded')
    else:
        for k in key.split('.'):
            c = c[k]
        print(c)
