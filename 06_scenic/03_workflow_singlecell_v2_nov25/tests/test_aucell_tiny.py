# 廉价合成/合同测试：不以小数据通过替代真实流程验收。

"""Run only in existing container. 7 cells x 100 genes; never project data."""

import numpy as np, pandas as pd
from ctxcore.genesig import GeneSignature
from pyscenic.aucell import aucell

r = np.random.RandomState(1)
genes = ['G%d' % i for i in range(100)]
x = pd.DataFrame(
    r.poisson(2, size=(7, 100)), columns=genes, index=['c%d' % i for i in range(7)]
)
s = [
    GeneSignature('TF(+)', gene2weight=genes[:10]),
    GeneSignature('TF(-)', gene2weight=genes[20:35]),
]
kwargs = dict(
    auc_threshold=0.05, noweights=True, normalize=False, seed=1, num_workers=1
)
a = aucell(x, s, **kwargs)
b = pd.concat([aucell(x.iloc[i : i + 3], s, **kwargs) for i in range(0, 7, 3)])
assert np.isfinite(a.to_numpy()).all()
assert list(a.columns) == list(b.columns)
assert np.allclose(a, b)
assert list(x.columns) == genes
print(
    'PASS: tiny AUCell finite, canonical IDs preserved, batch/unbatched equal, fixed training universe'
)
# Exercise OUR complete 13 scorer, not only the upstream library: same tiny cells, source files and biological aggregation.
from pathlib import Path
import os, tempfile, subprocess, sys, yaml, h5py
from scipy.sparse import csc_matrix

ROOT = Path(__file__).resolve().parents[1]
(ROOT / '_scratch/tests').mkdir(parents=True, exist_ok=True)
with tempfile.TemporaryDirectory(dir=ROOT / '_scratch/tests') as td:
    d = Path(td)
    c = yaml.safe_load((ROOT / 'config.yaml').read_text())
    c['_runtime_transaction'] = True
    c['_runtime_outputs'] = {k: str(d / k) for k in c['outputs']}
    src = d / 'cell_inputs/Root'
    src.mkdir(parents=True)
    (d / 'metacells').mkdir()
    (src / 'genes.txt').write_text('\n'.join(genes) + '\n')
    (d / 'metacells/training_genes.txt').write_text('\n'.join(genes) + '\n')
    cells = pd.DataFrame(
        {
            'cell': x.index,
            'organ': 'Root',
            'sample': ['lib1'] * 4 + ['lib2'] * 3,
            'replicate': ['bio1'] * 4 + ['bio2'] * 3,
            'cell_type': ['X', 'Y', 'X', 'Y', 'X', 'Y', 'X'],
            'detected_genes': (x > 0).sum(axis=1).values,
        }
    )
    cells.to_csv(src / 'cells.tsv', sep='\t', index=False)
    mat = csc_matrix(x.to_numpy().T)
    with h5py.File(src / 'counts_csc.h5', 'w') as f:
        f['p'] = mat.indptr
        f['i'] = mat.indices
        f['x'] = mat.data
    pairs = pd.DataFrame(
        [(sig.name, 'TF', g) for sig in s for g in sig.genes],
        columns=['regulon', 'TF', 'target_gene'],
    )
    pairs.to_csv(d / 'pairs.tsv', sep='\t', index=False)
    c['reuse_inputs'] = {'pairs': str(d / 'pairs.tsv')}
    cfg = d / 'tiny_score.yaml'
    cfg.write_text(yaml.safe_dump(c))
    env = os.environ.copy()
    env.update(
        SCENIC_STAGE='1', SCENIC_PROJECT_ROOT=str(ROOT), PYTHONDONTWRITEBYTECODE='1'
    )
    cmd = [
        sys.executable,
        str(ROOT / 'modules/13_after_scenic_v1/04_score_cell_activity.py'),
        '--config',
        str(cfg),
        '--organ',
        'Root',
    ]
    subprocess.run(cmd, env=env, cwd=d, check=True)
    observed = pd.read_csv(d / 'cell_activity/Root/cell_AUC.csv', index_col=0)
    assert np.allclose(observed.reindex(index=a.index, columns=a.columns), a)
    means = pd.read_csv(
        d / 'cell_activity/Root/replicate_cell_type_mean_AUC.tsv', sep='\t'
    )
    assert (
        'replicate' in means.columns
        and set(means.replicate) == {'bio1', 'bio2'}
        and means.n_scored.sum() == 7
    )
    # Negative universe/order test must reject, not silently score with a different ranking background.
    c['_runtime_outputs']['cell_activity'] = str(d / 'bad_background')
    cfg.write_text(yaml.safe_dump(c))
    (src / 'genes.txt').write_text('\n'.join(reversed(genes)) + '\n')
    bad = subprocess.run(
        cmd, env=env, cwd=d, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True
    )
    assert bad.returncode != 0 and 'universe' in bad.stderr.lower()
    print(
        'PASS: project module13 end-to-end tiny scoring matches canonical AUCell; biological-replicate means; wrong universe/order rejected'
    )
