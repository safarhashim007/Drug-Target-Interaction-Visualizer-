"""Opt-in runner for the original Molevia ESOL model; never trains or downloads."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

MODEL = "models/solubility_v1.skops"
CV = "results/cross_validation.json"
PINNED = {
    MODEL: "07d7f2306e6d2102677bbfdf55f22502835834417de8c5e01a54692773d2c520",
    CV: "a1707bdc7bd8b1bc161ac3de92381fb32ce7b45fa5d4a5c23da6be53c4a1bc3e",
}
SOURCE = ("features.py", "predict.py", "requirements-inference.txt")
WORKER = """
import contextlib, json, sys
from pathlib import Path
sys.path.insert(0, str(Path.cwd()))
with contextlib.redirect_stdout(sys.stderr):
    from rdkit import Chem
    smiles = sys.argv[1]
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or not 1 <= mol.GetNumAtoms() <= 200:
        raise ValueError("Invalid or unsupported molecule")
    from predict import predict_solubility
    result = predict_solubility(smiles)
print(json.dumps({"logS": float(result["logS"]),
                  "solubility_mol_L": float(result["solubility_mol_L"])}))
"""


def checked_file(root, relative):
    path = root / relative
    if not path.is_file() or path.resolve() != path:
        raise ValueError(f"Missing or unsafe bundle file: {relative}")
    return path


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def verify_bundle(bundle):
    root = Path(bundle).resolve()
    manifest = json.loads(checked_file(root, "artifact-hashes.json").read_text())
    hashes = manifest.get("sha256") if isinstance(manifest, dict) else None
    if not isinstance(hashes, dict):
        raise ValueError("Missing source hash map in release manifest")
    for name, expected in PINNED.items():
        if digest(checked_file(root, name)) != expected:
            raise ValueError(f"v1.0 checksum mismatch: {name}")
    for name in SOURCE:
        if digest(checked_file(root, name)) != hashes.get(name):
            raise ValueError(f"Manifest checksum mismatch: {name}")
    return root


def predict(bundle, smiles, *, trust_source=False):
    if not trust_source:
        raise ValueError("Review the local source first; then supply --trust-source")
    smiles = smiles.strip()
    if not 1 <= len(smiles) <= 1000:
        raise ValueError("SMILES must contain 1–1000 characters")
    root = verify_bundle(bundle)
    completed = subprocess.run(
        [sys.executable, "-I", "-c", WORKER, smiles],
        cwd=root, capture_output=True, text=True, timeout=60, check=False,
    )
    if completed.returncode:
        raise ValueError("Original inference failed; check SMILES and the isolated environment")
    result = json.loads(completed.stdout)
    logs, molar = float(result["logS"]), float(result["solubility_mol_L"])
    if not math.isfinite(logs) or not math.isfinite(molar) or molar <= 0:
        raise ValueError("Invalid model output")
    return {"logS": logs, "solubility_mol_L": molar}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bundle", required=True, type=Path)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("verify")
    prediction = sub.add_parser("predict")
    prediction.add_argument("--smiles", required=True)
    prediction.add_argument("--trust-source", action="store_true")
    args = parser.parse_args(argv)
    try:
        if args.command == "verify":
            verify_bundle(args.bundle)
            print("Model and CV match v1.0 pins; source files match their manifest.")
        else:
            print(json.dumps(predict(args.bundle, args.smiles, trust_source=args.trust_source)))
    except (OSError, ValueError, TypeError, KeyError, subprocess.TimeoutExpired) as exc:
        parser.exit(1, f"Solubility v1.0: {exc}\n")


if __name__ == "__main__":
    main()
