#!/usr/bin/env python3
# 单步执行入口：输入配置与阶段名，输出该阶段产物及完成契约。
# 不自动提交作业；上游失败、混批或已有输出时按原逻辑拒绝继续。

"""Explicit ONE-stage runner. No automatic sbatch, no full-pipeline command."""

import argparse, json, os, sys, subprocess, uuid, datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path[:0] = [str(ROOT / 'modules'), str(ROOT / 'tools')]
from config_utils import read_yaml, contained
from state import sha, atomic_json, inventory, validate_completed
import yaml

# stage: output key, prerequisites, source, interpreter
# 一、声明各阶段的输出键、直接依赖、脚本与解释器。
STAGES = {
    '14': ('rstudio', ['13d'], '14_rstudio_after_scenic_v1/03_rice_cell_types.R', 'r'),
    '01': ('tss', [], '01_tss/prepare_gene_tss_fasta.py', 'python'),
    '02a': (
        'cisbp_records',
        [],
        '02_cisbp/01_extract_CISBP_motif_TF_records.py',
        'python',
    ),
    '02b': ('cisbp_mapping', ['02a'], '02_cisbp/02_map_CISBP_TFs_to_MSU7.py', 'python'),
    '02c': (
        'cisbp_checked',
        ['02b'],
        '02_cisbp/03_check_CISBP_motifs_and_PWM.py',
        'python',
    ),
    '02d': (
        'cisbp_final',
        ['02c'],
        '02_cisbp/04_build_CISBP_cb_and_annotations.py',
        'python',
    ),
    '03a': (
        'plant_records',
        [],
        '03_planttfdb/01_extract_PlantTFDB_motif_TF_records.py',
        'python',
    ),
    '03b': (
        'plant_matrices',
        ['03a'],
        '03_planttfdb/02_extract_PlantTFDB_motif_matrices.py',
        'python',
    ),
    '03c': (
        'plant_checked',
        ['03a', '03b'],
        '03_planttfdb/03_check_PlantTFDB_MSU7_inputs.py',
        'python',
    ),
    '03d': (
        'plant_final',
        ['03c'],
        '03_planttfdb/04_build_PlantTFDB_cb_and_annotations.py',
        'python',
    ),
    '04a': (
        'combined_sources',
        ['01', '02d', '03d'],
        '04_combined/01_check_CISBP_PlantTFDB_finals.py',
        'python',
    ),
    '04b': (
        'combined_matrices',
        ['04a'],
        '04_combined/02_compare_CISBP_PlantTFDB_motifs.py',
        'python',
    ),
    '04c': (
        'combined_final',
        ['04b'],
        '04_combined/03_build_CISBP_PlantTFDB_combined_reference.py',
        'python',
    ),
    '04d': (
        'combined_validation',
        ['04c'],
        '04_combined/04_validate_CISBP_PlantTFDB_combined_reference.py',
        'python',
    ),
    '05': ('rankings', ['01', '04c', '04d'], '05_rankings/build_rankings.py', 'python'),
    '05v': (
        'rankings_validation',
        ['05', '01', '04c'],
        '05_rankings/02_validate_rankings.py',
        'container',
    ),
    '06': (
        'metacells',
        ['05', '05v', '04c'],
        '06_metacells/01_prepare_metacells.R',
        'r',
    ),
    '07': ('grn', ['06'], '07_grn/run_GRN.py', 'container'),
    '08': ('ctx', ['07', '05', '06', '04c'], '08_ctx/run_ctx.py', 'container'),
    '09': ('regulon_export', ['08'], '09_regulon_export/regulon2gmt.py', 'container'),
    '10': ('aucell', ['08', '06'], '10_aucell/run_AUCell.py', 'container'),
    '11': ('summary', ['08'], '11_summary/03_summarize_regulons.py', 'container'),
    '12a': ('activity', ['10', '06'], '12_visualization/01_plot_organ_activity.R', 'r'),
    '12b': ('network', ['11'], '12_visualization/02_plot_TF_network.R', 'r'),
    '13a': ('organ_rss', ['10', '06'], '13_after_scenic_v1/01_organ_RSS.R', 'r'),
    '13b': (
        'coactivity',
        ['10', '06'],
        '13_after_scenic_v1/02_regulon_coactivity.R',
        'r',
    ),
    '13c': (
        'cell_inputs',
        ['06'],
        '13_after_scenic_v1/03_export_cell_counts.R',
        'r_organs',
    ),
    '13d': (
        'cell_activity',
        ['13c', '11', '06'],
        '13_after_scenic_v1/04_score_cell_activity.py',
        'container_organs',
    ),
}


# 二、真实重复的证据门槛：不把文库编号自动当独立生物重复。
def replicate_gate(c):
    import csv

    p = ROOT / c['replicates']['mapping']
    with p.open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    if len(rows) != 16 or any(
        r['biological_independence_confirmed'] != 'yes'
        or not r.get('biological_replicate', '').strip()
        for r in rows
    ):
        raise ValueError(
            'BLOCKED:16 libraries are mapped to GSMs, but independent biological replicates not confirmed; inspect docs/replicate_map.tsv'
        )
    if len({r['sample'] for r in rows}) != len(rows):
        raise ValueError('Duplicate sample mapping')
    return rows


# 三、只执行指定单步；先核验契约，再在事务目录计算，成功后发布。
def run(stage, config):
    c = read_yaml(config)
    raw = yaml.safe_load(Path(config).read_text())
    fingerprint = sha(config)
    if Path(c['project_root']) != ROOT:
        raise ValueError('Config project root differs from runner')
    key, deps, script, kind = STAGES[stage]
    final = Path(c['outputs'][key])
    required = {
        '05': c['parameters']['rankings']['threads'],
        '06': c['parameters']['metacells']['cores'],
        '07': c['parameters']['grn']['workers'],
        '08': c['parameters']['ctx']['workers'],
        '10': c['parameters']['aucell']['workers'],
    }.get(stage, 1)
    if int(os.environ.get('SLURM_CPUS_PER_TASK', required)) < required:
        raise ValueError('Insufficient allocated CPUs')
    if (
        stage == '07'
        and 'SLURM_MEM_PER_NODE' in os.environ
        and float(os.environ['SLURM_MEM_PER_NODE']) * 2**20
        < c['slurm']['memory_gib'] * 2**30
    ):
        raise ValueError('GRN allocated memory below declared budget')
    if final.exists():
        raise FileExistsError('Never overwrite existing output: ' + str(final))
    depman = {}
    for d in deps:
        p = c['outputs'][STAGES[d][0]]
        m = validate_completed(p, c['run_id'], fingerprint)
        expected = {
            str(f.relative_to(ROOT)): sha(f)
            for f in sorted((ROOT / 'modules').rglob('*'))
            if f.is_file() and f.suffix in ['.py', '.R', '.sh']
        }
        if m.get('code_tree') != expected:
            raise ValueError('Source changed since upstream completion')
        if m.get('replicate_map_sha256') and m['replicate_map_sha256'] != sha(
            ROOT / c['replicates']['mapping']
        ):
            raise ValueError('Replicate mapping changed')
        depman[d] = sha(Path(p) / '_SUCCESS.json')
    if stage in ['06', '13c', '13d']:
        replicate_gate(c)
    scratch = ROOT / '_scratch'
    scratch.mkdir(exist_ok=True)
    locks = scratch / 'locks'
    locks.mkdir(exist_ok=True)
    lock = locks / (stage + '.lock')
    with lock.open('x') as f:
        f.write(str(os.getpid()))
    tid = stage + '_' + uuid.uuid4().hex[:10]
    tx = scratch / 'transactions' / tid
    tx.mkdir(parents=True)
    produced = tx / 'output'
    runtime = tx / 'runtime.yaml'
    raw['_runtime_transaction'] = True
    raw['_runtime_outputs'] = {key: str(produced)}
    runtime.write_text(yaml.safe_dump(raw, allow_unicode=True, sort_keys=False))
    env = os.environ.copy()
    env.update(
        OMP_NUM_THREADS='1',
        OPENBLAS_NUM_THREADS='1',
        MKL_NUM_THREADS='1',
        PYTHONPATH=os.pathsep.join(p for p in sys.path if p),
        SCENIC_PYTHON=sys.executable,
        SCENIC_STAGE='1',
        SCENIC_PROJECT_ROOT=str(ROOT),
        PYTHONDONTWRITEBYTECODE='1',
        PYTHONPYCACHEPREFIX=str(scratch / 'cache/python'),
        TMPDIR=str(scratch / 'tmp'),
        SINGULARITY_CACHEDIR=str(scratch / 'cache/singularity'),
        SINGULARITY_TMPDIR=str(scratch / 'tmp'),
        R_USER=str(tx),
        HOME=str(ROOT),
    )
    for p in [
        'tmp',
        'cache/singularity',
        'cache/python',
        'container_tmp',
        'container_var_tmp',
    ]:
        (scratch / p).mkdir(parents=True, exist_ok=True)
    (ROOT / 'logs').mkdir(exist_ok=True)
    log = ROOT / 'logs' / (tid + '.log')
    software = c['software']
    program = ROOT / 'modules' / script
    command = (
        [str(program), str(runtime)]
        if kind.startswith('r')
        else [str(program), '--config', str(runtime)]
    )
    if kind.startswith('r'):
        prefix = [software['rscript'], '--vanilla']
    elif kind.startswith('container'):
        prefix = [
            software['singularity'],
            'exec',
            '--cleanenv',
            '--containall',
            '--no-home',
            '--pwd',
            str(ROOT),
            '--bind',
            c['container_bind']
            + f',{scratch}/container_tmp:/tmp:rw,{scratch}/container_var_tmp:/var/tmp:rw',
            software['pyscenic_image'],
            'env',
            'SCENIC_STAGE=1',
            'SCENIC_PROJECT_ROOT=' + str(ROOT),
            'PYTHONDONTWRITEBYTECODE=1',
            'TMPDIR=' + str(scratch / 'tmp'),
            'HOME=' + str(ROOT),
            'XDG_CACHE_HOME=' + str(scratch / 'cache'),
            'MPLCONFIGDIR=' + str(scratch / 'cache/mpl'),
            'NUMBA_CACHE_DIR=' + str(scratch / 'cache/numba'),
            'python',
        ]
    else:
        prefix = [sys.executable]
    try:
        with log.open('x') as f:
            for organ in (
                c['parameters']['organ_order'] if kind.endswith('_organs') else [None]
            ):
                suffix = (
                    ([organ] if kind == 'r_organs' else ['--organ', organ])
                    if organ
                    else []
                )
                cmd = prefix + command + suffix
                f.write(json.dumps(cmd) + '\n')
                f.flush()
                subprocess.run(
                    cmd, cwd=tx, env=env, stdout=f, stderr=subprocess.STDOUT, check=True
                )
        if not produced.is_dir() or not any(produced.iterdir()):
            raise ValueError('No output')
        if any(p.name.endswith('.tmp') for p in produced.rglob('*')):
            raise ValueError('Unfinished temporary output remains')
        files = inventory(produced)
        if not files or not any(Path(produced / f).stat().st_size > 0 for f in files):
            raise ValueError('No nonempty products')
        raw_inputs = {}
        for name, value in raw['inputs'].items():
            source = Path(value)
            if source.is_file():
                raw_inputs[name] = {
                    'path': str(source.resolve()),
                    'sha256': sha(source),
                }
            elif source.is_dir():
                raw_inputs[name] = {
                    'path': str(source.resolve()),
                    'files': inventory(source),
                }
        m = {
            'raw_inputs': raw_inputs,
            'software': {
                k: {'path': v, 'sha256': sha(v) if Path(v).is_file() else None}
                for k, v in c['software'].items()
            },
            'status': 'complete',
            'run_id': c['run_id'],
            'stage': stage,
            'config_sha256': fingerprint,
            'source_sha256': sha(program),
            'replicate_map_sha256': (
                sha(ROOT / c['replicates']['mapping'])
                if stage
                in [
                    '06',
                    '07',
                    '08',
                    '09',
                    '10',
                    '11',
                    '12a',
                    '12b',
                    '13a',
                    '13b',
                    '13c',
                    '13d',
                    '14',
                ]
                else None
            ),
            'code_tree': {
                str(f.relative_to(ROOT)): sha(f)
                for f in sorted((ROOT / 'modules').rglob('*'))
                if f.is_file() and f.suffix in ['.py', '.R', '.sh']
            },
            'dependencies': depman,
            'files': files,
            'utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
            'log': str(log),
        }
        atomic_json(produced / '_SUCCESS.json', m)
        final.parent.mkdir(parents=True, exist_ok=True)
        if final.exists():
            raise FileExistsError(str(final))
        produced.rename(final)
        print(
            json.dumps(
                {
                    'status': 'complete',
                    'stage': stage,
                    'output': str(final),
                    'log': str(log),
                }
            )
        )
    except BaseException as e:
        atomic_json(
            tx / 'FAILED.json', {'status': 'failed', 'error': repr(e), 'log': str(log)}
        )
        raise
    finally:
        lock.unlink()


# 四、廉价预检：只核对路径/配置/重复映射，不读取真实对象。
def preflight(config):
    c = read_yaml(config)
    fail = []
    if Path(c['project_root']) != ROOT:
        fail.append('project_root mismatch')
    for k, p in {
        **c['software'],
        **{
            k: v
            for k, v in c['inputs'].items()
            if k not in __import__('config_utils').PRODUCTS
        },
    }.items():
        if not Path(p).exists():
            fail.append('missing:' + k + ':' + str(p))
    try:
        replicate_gate(c)
    except Exception as e:
        fail.append(str(e))
    return {
        'scope': 'cheap paths/schema only; NO RDS read, NO analysis',
        'failures': fail,
        'full_RDS_PCA_not_inspected': True,
        'stages': list(STAGES),
    }


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--config', default=str(ROOT / 'config.yaml'))
    sub = p.add_subparsers(dest='action', required=True)
    sub.add_parser('preflight')
    q = sub.add_parser('run')
    q.add_argument('stage', choices=STAGES)
    q.add_argument('--execute', action='store_true')
    a = p.parse_args()
    if a.action == 'preflight':
        r = preflight(a.config)
        print(json.dumps(r, ensure_ascii=False, indent=2))
        sys.exit(bool(r['failures']))
    elif not a.execute:
        sys.exit('No computation. Explicit --execute required, after agreed scope.')
    else:
        run(a.stage, a.config)
