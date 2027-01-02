"""Run one test packet in its own environment and print one JSON result."""
import importlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
TESTS = dict(molecules=("molecules", "run"), quantum=("quantum", "run"), scores=("structures", "run_scores"),
             geometry=("structures", "run_geometry"), shapes=("shape", "run"), records=("pdbfile", "run"), contract=("contract", "run"))


def main(test, packet_path, want):
    from klara_chem.receipts import load, need, sha256
    need(sha256(packet_path) == want, "packet changed before the worker read it")
    module, entry = TESTS[test]
    mod = importlib.import_module("klara_chem."+module)
    cases = getattr(mod, entry)(load(packet_path), ROOT)
    sys.stdout.write(json.dumps(dict(cases=cases, versions=mod.versions()), sort_keys=True, allow_nan=False)+"\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
