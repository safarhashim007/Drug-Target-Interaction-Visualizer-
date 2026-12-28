import contextlib
import hashlib
import io
import json
import statistics
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from scripts import solubility_v1 as runner


class TestSolubilityBundle(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        pins = {}
        hashes = {}
        for name in (runner.MODEL, runner.CV, *runner.SOURCE):
            path = self.root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(name.encode())
            hashes[name] = hashlib.sha256(name.encode()).hexdigest()
            if name in (runner.MODEL, runner.CV):
                pins[name] = hashes[name]
        (self.root / "artifact-hashes.json").write_text(json.dumps({"sha256": hashes}))
        pin_patch = patch.object(runner, "PINNED", pins)
        pin_patch.start()
        self.addCleanup(pin_patch.stop)

    def test_verify_and_tampering(self):
        self.assertEqual(runner.verify_bundle(self.root), self.root.resolve())
        (self.root / runner.MODEL).write_text("changed")
        with self.assertRaisesRegex(ValueError, "v1.0 checksum"):
            runner.verify_bundle(self.root)

    def test_source_tampering(self):
        (self.root / "features.py").write_text("changed")
        with self.assertRaisesRegex(ValueError, "Manifest checksum"):
            runner.verify_bundle(self.root)

    def test_missing_and_symlink(self):
        path = self.root / "predict.py"
        path.unlink()
        with self.assertRaisesRegex(ValueError, "Missing or unsafe"):
            runner.verify_bundle(self.root)
        path.symlink_to(self.root / "features.py")
        with self.assertRaisesRegex(ValueError, "Missing or unsafe"):
            runner.verify_bundle(self.root)

    def test_manifest_format(self):
        (self.root / "artifact-hashes.json").write_text("{}")
        with self.assertRaisesRegex(ValueError, "hash map"):
            runner.verify_bundle(self.root)

    @patch.object(runner.subprocess, "run")
    def test_opt_in_and_input_limits(self, run):
        for smiles, trust in [("CCO", False), (" ", True), ("C" * 1001, True)]:
            with self.assertRaises(ValueError):
                runner.predict(self.root, smiles, trust_source=trust)
        run.assert_not_called()

    @patch.object(runner.subprocess, "run")
    def test_original_output_contract(self, run):
        run.return_value = subprocess.CompletedProcess([], 0, '{"logS": -2, "solubility_mol_L": 0.01}')
        self.assertEqual(runner.predict(self.root, " CCO ", trust_source=True),
                         {"logS": -2.0, "solubility_mol_L": 0.01})
        self.assertEqual(run.call_args.args[0][-1], "CCO")
        self.assertEqual(run.call_args.kwargs["cwd"], self.root.resolve())

    @patch.object(runner.subprocess, "run")
    def test_inference_failures(self, run):
        run.return_value = subprocess.CompletedProcess([], 1, "")
        with self.assertRaisesRegex(ValueError, "Original inference failed"):
            runner.predict(self.root, "CCO", trust_source=True)
        for output in ['{"logS": NaN, "solubility_mol_L": 1}',
                       '{"logS": -2, "solubility_mol_L": 0}']:
            run.return_value = subprocess.CompletedProcess([], 0, output)
            with self.assertRaisesRegex(ValueError, "Invalid model output"):
                runner.predict(self.root, "CCO", trust_source=True)

    def test_cli(self):
        with contextlib.redirect_stdout(io.StringIO()) as output:
            runner.main(["--bundle", str(self.root), "verify"])
        self.assertIn("match v1.0 pins", output.getvalue())
        with patch.object(runner, "predict", return_value={"logS": -2}):
            with contextlib.redirect_stdout(io.StringIO()) as output:
                runner.main(["--bundle", str(self.root), "predict", "--smiles", "CCO", "--trust-source"])
        self.assertEqual(json.loads(output.getvalue()), {"logS": -2})
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as error:
            runner.main(["--bundle", str(self.root), "predict", "--smiles", "CCO"])
        self.assertEqual(error.exception.code, 1)


class TestSavedEvaluation(unittest.TestCase):
    def test_pinned_fold_results(self):
        path = Path(__file__).resolve().parents[1] / "validation/results/solubility_v1.cross_validation.json"
        self.assertEqual(runner.digest(path), runner.PINNED[runner.CV])
        results = json.loads(path.read_text())
        self.assertEqual(set(results), {"Baseline", "RandomForest", "ExtraTrees", "GradientBoosting"})
        for model in results.values():
            folds = model["folds"]
            self.assertEqual([f["fold"] for f in folds], [1, 2, 3, 4, 5])
            self.assertEqual([f["test_size"] for f in folds], [315, 253, 181, 181, 181])
            for metric in ("RMSE", "MAE", "R2"):
                values = [f[metric] for f in folds]
                self.assertAlmostEqual(statistics.mean(values), model["summary"][metric]["mean"])
                self.assertAlmostEqual(statistics.stdev(values), model["summary"][metric]["std"])
