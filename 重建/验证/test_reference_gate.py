"""Exercise reference-failure paths on a labeled temporary copy of actual evidence."""

from argparse import ArgumentParser
import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from run_cases import require, sha


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("verification", type=Path)
    parser.add_argument("run", type=Path)
    args = parser.parse_args()
    control = "p1-gamma"
    gate = args.verification / "compare_groups.py"
    with TemporaryDirectory(prefix="iso-synthetic-reference-gate-") as scratch:
        root = Path(scratch)
        evidence = root / "run"
        shutil.copytree(args.run, evidence)
        original = json.loads((evidence / "reference-freeze.json").read_text())
        relative = f"reference/{control}.stdout"
        for state in ("reference_error", "reference_unparseable", "reference_missing"):
            meta = json.loads(json.dumps(original))
            if state == "reference_error":
                meta["cases"][control]["exit"] = 9
                (evidence / relative).write_bytes(b"")
            elif state == "reference_unparseable":
                (evidence / relative).write_bytes(b"deliberately malformed synthetic reference")
            else:
                meta["cases"].pop(control)
            meta["files"][relative] = sha(evidence / relative)
            (evidence / "reference-freeze.json").write_text(json.dumps(meta) + "\n")
            report = root / f"{state}.json"
            result = subprocess.run([sys.executable, "-B", str(gate), str(args.verification), str(evidence), str(report)],
                                    check=False, capture_output=True, text=True)
            require(result.returncode == 2, f"{state}: {result.returncode}, {result.stderr}")
            data = json.loads(report.read_text())
            require(data["cases"][control]["status"] == state and data["exact_matches"] == 10,
                    f"{state}: surviving references or diagnostic lost")
            print(f"{state}: synthetic scratch check kept 10 real matched records and returned exit 2")


if __name__ == "__main__":
    main()
