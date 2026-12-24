"""未来待授权运行：当前07已是multiprocessing；本轮仅修改/AST解析此文件，未运行。"""
import argparse
import ast
import contextlib
import copy
import io
import json
import os
import runpy
import subprocess
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest.mock import patch

import yaml

parser = argparse.ArgumentParser()
parser.add_argument("--root", type=Path, required=True)
parser.add_argument("--baseline", type=Path, required=True)
parser.add_argument("--evidence", type=Path, required=True)
parser.add_argument("--execute-tests", action="store_true", help="未来明确授权后才运行mock测试")
args = parser.parse_args()
if not args.execute_tests:
    parser.error("当前记录为NOT_RUN；执行测试需要另行授权并显式加--execute-tests")
ROOT = args.root.resolve()
BASELINE = args.baseline.resolve()
args.evidence.mkdir(parents=True, exist_ok=False)
sys.path[:0] = [str(ROOT), str(ROOT / "modules"), str(ROOT / "tools")]
import workflow
import config_utils
from state import sha

REPORTS = []
REAL_RUN = subprocess.run


def module(name, **attributes):
    value = types.ModuleType(name)
    value.__dict__.update(attributes)
    return value


def config(home):
    """只替换小文件位置，科学参数直接来自当前真实配置。"""
    cfg = yaml.safe_load((ROOT / "config.yaml").read_text())
    cfg["project_root"] = str(ROOT)
    cfg["inputs"].update({
        "metacell_loom": str(home / "loom data.loom"),
        "grn_tf_list": str(home / "Rice TF list.txt"),
        "grn_adjacencies": str(home / "adjacencies input.tsv"),
        "rankings": str(home / "rankings [rice].feather"),
        "combined_reference": str(home / "rice reference"),
    })
    cfg["outputs"] = {"grn": str(home / "grn"), "ctx": str(home / "ctx")}
    return cfg


def run_multiprocessing_shell(cfg, case, home):
    """未来测试才会调用：假入口只记录参数，不读取loom或运行算法。"""
    home.mkdir(parents=True)
    trace = home / "argv.json"
    program = home / "arboreto_with_multiprocessing.py"
    program.write_text(
        "#!" + sys.executable + "\n"
        "import json, os, sys\n"
        "json.dump(sys.argv[1:], open(os.environ['CASE_TRACE'], 'w'))\n"
        "sys.exit(9 if os.environ['CASE_KIND'] == 'failure' else 0)\n"
    )
    program.chmod(0o755)
    env = dict(os.environ, SCENIC_STAGE="1", SCENIC_GRN_CONFIGURED="1",
               CASE_TRACE=str(trace), CASE_KIND=case,
               PATH=str(home) + os.pathsep + os.environ.get("PATH", ""))
    values = [cfg["inputs"]["metacell_loom"], cfg["inputs"]["grn_tf_list"],
              str(home / "adjacencies.tsv"), str(cfg["parameters"]["grn"]["workers"]),
              str(cfg["parameters"]["grn"]["seed"])]
    result = REAL_RUN(["bash", str(ROOT / "modules/07_grn/run_GRN.sh"), *values],
                      env=env, capture_output=True, text=True)
    return result, json.loads(trace.read_text()), values


def run_ctx(entry, cfg, case, home):
    """旧入口直接mock；新入口真正执行bash，再由假的pyscenic记录argv。"""
    trace = home / "argv.json"
    bin_dir = home / "bin"
    bin_dir.mkdir()
    executable = bin_dir / "pyscenic"
    executable.write_text(
        "#!" + sys.executable + "\n"
        "import json, os, sys\nfrom pathlib import Path\n"
        "json.dump(['pyscenic'] + sys.argv[1:], open(os.environ['CASE_TRACE'], 'w'))\n"
        "case = os.environ['CASE_KIND']\n"
        "if case == 'process_failure': sys.exit(9)\n"
        "if case != 'missing':\n"
        " p = Path(sys.argv[sys.argv.index('--output')+1])\n"
        " p.write_text('' if case == 'empty' else 'synthetic ctx payload\\n')\n"
    )
    executable.chmod(0o755)

    def output_dir(value):
        p = Path(value)
        p.mkdir(parents=True, exist_ok=False)
        return p

    def signatures(path):
        if case == "no_regulons":
            return []
        names = ["TF1(+)", "TF1(+)"] if case == "duplicate" else ["TF1(+)"]
        return [types.SimpleNamespace(name=name) for name in names]

    def runner(command, **kwargs):
        # Actual bash is always exercised, including quoting of paths containing spaces/brackets.
        if command[0] == "bash":
            return REAL_RUN(command, **kwargs, stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, text=True)
        return REAL_RUN([str(executable), *command[1:]], **kwargs,
                        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)

    env = dict(os.environ, SCENIC_STAGE="1", CASE_TRACE=str(trace), CASE_KIND=case,
               PATH=str(bin_dir) + os.pathsep + os.environ.get("PATH", ""))
    fake_subprocess = module("subprocess", run=runner)
    mocks = {
        "config_utils": module("config_utils", load_config=lambda: cfg,
                               new_output_dir=output_dir),
        "subprocess": fake_subprocess,
        "pyscenic": module("pyscenic"),
        "pyscenic.cli": module("pyscenic.cli"),
        "pyscenic.cli.utils": module("pyscenic.cli.utils", load_signatures=signatures),
    }
    error = None
    with patch.dict(sys.modules, mocks), patch.dict(os.environ, env, clear=True), \
            contextlib.redirect_stdout(io.StringIO()):
        try:
            runpy.run_path(str(entry), run_name="__main__")
        except Exception as exc:
            error = {"class": type(exc).__name__, "returncode": getattr(exc, "returncode", None)}
    qc = Path(cfg["outputs"]["ctx"]) / "QC.json"
    return {"argv": json.loads(trace.read_text()) if trace.exists() else None,
            "error": error, "qc": json.loads(qc.read_text()) if qc.exists() else None}


class CaseAlignment(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(dir=args.evidence)
        self.home = Path(self.temp.name)

    def tearDown(self):
        self.temp.cleanup()

    def test_multiprocessing_command_pending(self):
        for case in ["success", "failure"]:
            with self.subTest(case=case):
                home = self.home / (case + " argv")
                cfg = config(home)
                result, argv, values = run_multiprocessing_shell(cfg, case, home)
                expected = [values[0], values[1], "--method", "grnboost2",
                            "--output", values[2], "--num_workers", values[3],
                            "--seed", values[4]]
                self.assertEqual(argv, expected)
                self.assertEqual(result.returncode, 9 if case == "failure" else 0)
                REPORTS.append({"kind": "GRN_multiprocessing", "case": case, "passed": True})

    def test_ctx_actual_shell_argv_qc_and_failures(self):
        for case in ["success", "both_flags", "process_failure", "empty", "missing",
                     "no_regulons", "duplicate", "existing"]:
            with self.subTest(case=case):
                values = []
                for version, source in [("old", BASELINE), ("new", ROOT)]:
                    home = self.home / (case + " " + version)
                    home.mkdir()
                    cfg = config(home)
                    if case == "both_flags":
                        cfg["parameters"]["ctx"].update(mask_dropouts=True, all_modules=True)
                    if case == "existing":
                        Path(cfg["outputs"]["ctx"]).mkdir(parents=True)
                    result = run_ctx(source / "modules/08_ctx/run_ctx.py", cfg, case, home)
                    values.append(json.dumps(result, sort_keys=True).replace(str(home), "<CASE>"))
                self.assertEqual(values[0], values[1])
                new = json.loads(values[1])
                if case in ["success", "both_flags"]:
                    self.assertIsNone(new["error"])
                    self.assertEqual(new["qc"]["regulons"], 1)
                else:
                    self.assertIsNotNone(new["error"])
                    self.assertIsNone(new["qc"])
                REPORTS.append({"kind": "ctx", "case": case, "passed": True,
                                "actual_shell_argv_same": True, "error": new["error"]})

    def test_unconfigured_entrypoints_refuse(self):
        env = dict(os.environ)
        env.pop("SCENIC_STAGE", None)
        env.pop("SCENIC_CTX_CONFIGURED", None)
        result = REAL_RUN(["bash", str(ROOT / "modules/08_ctx/run_ctx.sh")], env=env,
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        self.assertEqual(result.returncode, 64)
        with patch.dict(os.environ, env, clear=True):
            with self.assertRaisesRegex(RuntimeError, "direct stages disabled"):
                config_utils.load_config()
        for path in ["07_grn/run_GRN.slurm", "08_ctx/run_ctx.slurm", "07_grn/run_GRN.sh"]:
            result = REAL_RUN(["bash", str(ROOT / "modules" / path)], env=env,
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            self.assertEqual(result.returncode, 64)

    def test_multiprocessing_configuration_pending(self):
        source = (ROOT / "workflow.py").read_text()
        self.assertEqual(workflow.STAGES["07"][2], "07_grn/run_GRN.py")
        self.assertIn("f.suffix in ['.py', '.R', '.sh']", source)
        raw = yaml.safe_load((ROOT / "config.yaml").read_text())
        raw["project_root"] = str(ROOT)
        raw["slurm"]["cpus"] = 16
        path = self.home / "config.yaml"
        path.write_text(yaml.safe_dump(raw))
        self.assertEqual(config_utils.read_yaml(path)["parameters"]["grn"]["workers"], 16)
        raw["parameters"]["grn"]["threads_per_worker"] = 4
        path.write_text(yaml.safe_dump(raw))
        with self.assertRaisesRegex(ValueError, "Stale Dask"):
            config_utils.read_yaml(path)

    def test_shell_is_hashed_and_mismatched_upstream_refused(self):
        cfg = yaml.safe_load((ROOT / "config.yaml").read_text())
        cfg["project_root"] = str(ROOT)
        toy = self.home / "toy.txt"
        toy.write_text("synthetic")
        cfg["inputs"], cfg["software"] = {"toy": str(toy)}, {"toy": str(toy)}
        cfg["result_dir"] = str((self.home / "outputs").relative_to(ROOT))
        cfg_file = self.home / "config.yaml"
        cfg_file.write_text(yaml.safe_dump(cfg))
        child = self.home / "toy_step.py"
        child.write_text(
            "import sys\nfrom pathlib import Path\n"
            "sys.path.insert(0," + repr(str(ROOT / "modules")) + ")\n"
            "from config_utils import load_config,new_output_dir\n"
            "c=load_config(); p=new_output_dir(c['outputs']['tss']); (p/'toy.txt').write_text('tiny')\n"
        )
        relative = os.path.relpath(child, ROOT / "modules")
        workflow.STAGES["case_probe"] = ("tss", [], relative, "python")
        workflow.STAGES["case_probe_after"] = ("ctx", ["case_probe"], relative, "python")
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                workflow.run("case_probe", cfg_file)
            parsed = config_utils.read_yaml(cfg_file)
            manifest = Path(parsed["outputs"]["tss"]) / "_SUCCESS.json"
            data = json.loads(manifest.read_text())
            rel = "modules/08_ctx/run_ctx.sh"
            self.assertEqual(data["code_tree"][rel], sha(ROOT / rel))
            # Only the synthetic manifest is mutated; never change the real script.
            data["code_tree"][rel] = "0" * 64
            manifest.write_text(json.dumps(data))
            with self.assertRaisesRegex(ValueError, "Source changed"):
                workflow.run("case_probe_after", cfg_file)
            self.assertFalse(Path(parsed["outputs"]["ctx"]).exists())
        finally:
            workflow.STAGES.pop("case_probe")
            workflow.STAGES.pop("case_probe_after")


suite = unittest.defaultTestLoader.loadTestsFromTestCase(CaseAlignment)
result = unittest.TextTestRunner(verbosity=2).run(suite)
(args.evidence / "focused_results.json").write_text(json.dumps({
    "test_methods_run": result.testsRun,
    "success": result.wasSuccessful(),
    "cases": REPORTS,
    "case_count": len(REPORTS),
    "scope": "synthetic files and mocked algorithms; future mock-only multiprocessing/ctx argv; NOT RUN in migration task",
    "not_validated": ["actual multiprocessing processes and memory", "actual pySCENIC algorithms and container runtime",
                      "container pandas TSV reader (host lacks pandas; DataFrame interface mocked)",
                      "real rankings/annotations/loom contents", "real biological replicate independence"],
}, ensure_ascii=False, indent=2))
sys.exit(not result.wasSuccessful())
