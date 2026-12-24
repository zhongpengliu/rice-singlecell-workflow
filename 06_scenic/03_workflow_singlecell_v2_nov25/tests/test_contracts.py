# 廉价合成/合同测试：不以小数据通过替代真实流程验收。

import unittest, tempfile, json, sys, ast, subprocess, copy
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / 'modules'), str(ROOT / 'tools')]
import yaml
from state import sha, inventory, atomic_json, validate_completed
from regulon_contract import summarize, retained_members
from reuse_policy import check_rankings_reuse
from config_utils import read_yaml
import workflow


class Contracts(unittest.TestCase):
    def setUp(self):
        (ROOT / '_scratch/tests').mkdir(parents=True, exist_ok=True)
        self.tmp = tempfile.TemporaryDirectory(dir=ROOT / '_scratch/tests')
        self.d = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def manifest(self):
        p = self.d / 'out'
        p.mkdir()
        (p / 'data.txt').write_text('data')
        atomic_json(
            p / '_SUCCESS.json',
            {
                'status': 'complete',
                'run_id': 'A',
                'config_sha256': 'C',
                'files': inventory(p),
            },
        )
        return p

    def test_state_success(self):
        validate_completed(self.manifest(), 'A', 'C')

    def test_mixed_batch_rejected(self):
        with self.assertRaises(ValueError):
            validate_completed(self.manifest(), 'B', 'C')

    def test_different_config_rejected(self):
        with self.assertRaises(ValueError):
            validate_completed(self.manifest(), 'A', 'D')

    def test_interruption_rejected(self):
        p = self.d / 'partial'
        p.mkdir()
        (p / 'half').write_text('x')
        with self.assertRaises(ValueError):
            validate_completed(p, 'A', 'C')

    def test_failed_manifest_rejected(self):
        p = self.manifest()
        m = json.loads((p / '_SUCCESS.json').read_text())
        m['status'] = 'failed'
        (p / '_SUCCESS.json').write_text(json.dumps(m))
        with self.assertRaises(ValueError):
            validate_completed(p, 'A', 'C')

    def test_tampered_output_rejected(self):
        p = self.manifest()
        (p / 'data.txt').write_text('modified')
        with self.assertRaises(ValueError):
            validate_completed(p, 'A', 'C')

    def test_never_overwrite_atomic_scratch(self):
        p = self.d / 'x'
        p.write_text('original')
        with self.assertRaises(FileExistsError):
            atomic_json(p, {'overwrite': True})
        self.assertEqual(p.read_text(), 'original')

    def test_target_member_boundary(self):
        g = ['TF'] + ['G' + str(i) for i in range(9)]
        r = summarize('TF(+)', 'TF', g)
        self.assertEqual(
            (r['n_members'], r['n_nonself_targets'], r['contains_TF']), (10, 9, True)
        )

    def test_nonself_boundary(self):
        r = summarize('TF(+)', 'TF', ['G' + str(i) for i in range(10)])
        self.assertEqual((r['n_members'], r['n_nonself_targets']), (10, 10))

    def test_unique_ids_preserve_sign(self):
        self.assertNotEqual(
            summarize('TF(+)', 'TF', ['x'])['regulon'],
            summarize('TF(-)', 'TF', ['x'])['regulon'],
        )

    def test_universe_intersection(self):
        self.assertEqual(retained_members(['c', 'a', 'x'], ['a', 'b', 'c']), ['a', 'c'])

    def test_rankings_reuse_fail_closed(self):
        with self.assertRaises(ValueError):
            check_rankings_reuse({'n_motifs': 1403}, {'n_motifs': 1403})

    def test_dag(self):
        visited = set()

        def walk(k, stack):
            self.assertNotIn(k, stack)
            if k in visited:
                return
            self.assertTrue((ROOT / 'modules' / workflow.STAGES[k][2]).is_file())
            for dep in workflow.STAGES[k][1]:
                walk(dep, stack | {k})
            visited.add(k)

        for k in workflow.STAGES:
            walk(k, set())

    def cfg(self):
        c = yaml.safe_load((ROOT / 'config.yaml').read_text())
        c['project_root'] = str(ROOT)
        return c

    def parse_cfg(self, c):
        f = self.d / 'c.yaml'
        f.write_text(yaml.safe_dump(c))
        return read_yaml(f)

    def test_config_isolation(self):
        c = self.parse_cfg(self.cfg())
        self.assertTrue(all(ROOT in Path(x).parents for x in c['outputs'].values()))

    def test_escape_rejected(self):
        c = self.cfg()
        c['result_dir'] = '../old'
        with self.assertRaises(ValueError):
            self.parse_cfg(c)

    def test_reuse_not_implicitly_allowed(self):
        c = self.cfg()
        c['reuse_inputs'] = {'rankings': '/tmp/old.feather'}
        with self.assertRaises(ValueError):
            self.parse_cfg(c)

    def test_other_seeds_rejected(self):
        c = self.cfg()
        c['parameters']['grn']['seed'] = 42
        with self.assertRaises(ValueError):
            self.parse_cfg(c)

    def test_cpu_overcommit_rejected(self):
        c = self.cfg()
        c['parameters']['grn']['workers'] = 100
        with self.assertRaises(ValueError):
            self.parse_cfg(c)

    def test_real_replicate_definition_is_not_invented(self):
        with self.assertRaises(ValueError):
            workflow.replicate_gate(self.parse_cfg(self.cfg()))

    def test_transaction_success_and_no_overwrite(self):
        import os

        c = self.cfg()
        c['inputs'] = {'tiny_input': str(self.d / 'input.txt')}
        (self.d / 'input.txt').write_text('toy')
        c['software'] = {'tiny_tool': str(self.d / 'input.txt')}
        c['result_dir'] = str((self.d / 'results').relative_to(ROOT))
        config = self.d / 'txn.yaml'
        config.write_text(yaml.safe_dump(c))
        script = self.d / 'toy.py'
        script.write_text(
            "from pathlib import Path\nimport sys\nsys.path.insert(0,"
            + repr(str(ROOT / 'modules'))
            + ")\nfrom config_utils import load_config,new_output_dir\nc=load_config();p=new_output_dir(c['outputs']['tss']);(p/'toy.txt').write_text('only synthetic')\n"
        )
        workflow.STAGES['unit'] = (
            'tss',
            [],
            os.path.relpath(script, ROOT / 'modules'),
            'python',
        )
        try:
            workflow.run('unit', config)
            out = Path(read_yaml(config)['outputs']['tss'])
            validate_completed(out, c['run_id'], sha(config))
            with self.assertRaises(FileExistsError):
                workflow.run('unit', config)
        finally:
            workflow.STAGES.pop('unit')

    def test_transaction_failure_not_published(self):
        import os

        c = self.cfg()
        c['inputs'] = {}
        c['software'] = {}
        c['result_dir'] = str((self.d / 'bad_results').relative_to(ROOT))
        config = self.d / 'bad.yaml'
        config.write_text(yaml.safe_dump(c))
        script = self.d / 'fail.py'
        script.write_text("raise RuntimeError('expected synthetic failure')\n")
        workflow.STAGES['unit_fail'] = (
            'tss',
            [],
            os.path.relpath(script, ROOT / 'modules'),
            'python',
        )
        try:
            with self.assertRaises(subprocess.CalledProcessError):
                workflow.run('unit_fail', config)
            self.assertFalse(Path(read_yaml(config)['outputs']['tss']).exists())
        finally:
            workflow.STAGES.pop('unit_fail')

    def test_python_compile(self):
        for f in ROOT.rglob('*.py'):
            if '_scratch' not in f.parts:
                compile(f.read_text(), str(f), 'exec')

    def test_shell_syntax(self):
        for f in ROOT.rglob('*.slurm'):
            subprocess.run(['bash', '-n', str(f)], check=True)


if __name__ == '__main__':
    unittest.main(verbosity=2)
