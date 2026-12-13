"""Freeze local results before launching the independent, byte-bound ISO oracle."""

from argparse import ArgumentParser
import hashlib
import json
import re
from pathlib import Path
import shutil
import subprocess
import time

ISO_SHA = "242b2c6ef93b00007d580eef27a4540018d94467e52e9a0cb81c4c835b37ddc8"
ENV = {"PATH": "/usr/bin:/bin", "LC_ALL": "C"}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def collect_hashes(root, files):
    return {file.relative_to(root).as_posix(): sha(file) for file in sorted(files)}


def require(condition, error):
    if not condition:
        raise ValueError(error)


def write_json(path, data):
    with path.open("x", encoding="utf8") as stream:
        json.dump(data, stream, indent=2, ensure_ascii=False)
        stream.write("\n")


def verify_manifest(root, entries):
    for name, digest in entries.items():
        file = root / name
        require(file.is_file() and sha(file) == digest, f"frozen SHA-256 differs: {file}")


def save_response(out, name, response):
    (out / f"{name}.stdout").write_bytes(response.stdout)
    (out / f"{name}.stderr").write_bytes(response.stderr)


def candidate(args):
    root = args.verification.resolve(strict=True)
    source = args.source.resolve(strict=True)
    checked = args.checked.resolve(strict=True)
    release = args.release.resolve(strict=True)
    output = args.evidence.resolve()
    output.mkdir()
    local = output / "candidate"
    local.mkdir()
    work = args.work.resolve()
    work.mkdir()
    inputs = {name: digest for digest, name in
              [line.split("  ", 1) for line in (root / "input-sha256.txt").read_text().splitlines()]}
    verify_manifest(root, inputs)
    source_files = [source / "build.sh", *source.glob("src/*.f90")]
    report = {
        "selection_frozen_utc": time.strftime("%FT%TZ", time.gmtime()),
        "source_path": str(source),
        "source": collect_hashes(source, source_files),
        "input_path": str(root),
        "inputs": inputs,
        "compiler_records": collect_hashes(root, root.glob("*build.txt")) |
                            collect_hashes(root, root.glob("compiler-*.txt")),
        "checked_executable": {"path": str(checked), "sha256": sha(checked)},
        "release_executable": {"path": str(release), "sha256": sha(release)},
        "environment": ENV,
        "cases": {},
    }
    catalogue = root / "hall-catalogue.json"
    if catalogue.is_file():
        report["hall_catalogue_sha256"] = sha(catalogue)
    for relative, expected_digest in inputs.items():
        case = Path(relative).stem
        positive = relative.startswith("inputs/")
        kernel_workspace = work / case
        kernel_workspace.mkdir()
        data = (root / relative).read_bytes()
        require(hashlib.sha256(data).hexdigest() == expected_digest, f"{case}: changed input")
        observations = []
        for tag, executable in (("checked", checked), ("optimized", release)):
            trace = local / f"{case}.{tag}.files.txt"
            command = ["strace", "-qq", "-e", "trace=open,openat,creat,rename,unlink", "-o", str(trace), str(executable)]
            outcome = subprocess.run(command, input=data, capture_output=True, cwd=kernel_workspace,
                                     env=ENV, timeout=15, check=False)
            opened = re.findall(r'"([^"]+)"', trace.read_text())
            for path in opened:
                filename = Path(path).name
                runtime_library = re.fullmatch(r"(lib(?:gfortran|quadmath|gcc_s|m|c)\.so(?:\.[0-9]+)*|ld\.so\.cache)",
                                                filename)
                require(runtime_library and path.startswith("/"), f"{case}: unexpected file access {path}")
            observations.append(outcome)
        checked_result, release_result = observations
        save_response(local, case, checked_result)
        if release_result.stderr != checked_result.stderr:
            (local / f"{case}.release.stderr").write_bytes(release_result.stderr)
        require(checked_result.returncode == release_result.returncode, f"{case}: build-dependent exit")
        require(checked_result.stdout == release_result.stdout, f"{case}: build-dependent result")
        require(not list(kernel_workspace.iterdir()), f"{case}: solver accessed a writable file")
        if positive:
            require(checked_result.returncode == 0 and checked_result.stdout.startswith((b"ISO-SUBGROUP 1\n", b"ISO-SUBGROUP 2\n")),
                    f"{case}: positive input failed")
        else:
            require(checked_result.returncode != 0 and checked_result.stderr.startswith(b"ERROR: ")
                    and checked_result.stdout == b"", f"{case}: invalid input produced a result")
        report["cases"][case] = {
            "input": relative, "positive": positive, "exit": checked_result.returncode,
            "checked_stdout_sha256": hashlib.sha256(checked_result.stdout).hexdigest(),
            "optimized_stdout_sha256": hashlib.sha256(release_result.stdout).hexdigest(),
            "checked_stderr_sha256": hashlib.sha256(checked_result.stderr).hexdigest(),
            "optimized_stderr_sha256": hashlib.sha256(release_result.stderr).hexdigest(),
        }

    report["files"] = collect_hashes(output, local.glob("*"))
    seal = output / "candidate-freeze.json"
    write_json(seal, report)
    print(f"Frozen {len(report['cases'])} local results; candidate-freeze.json SHA-256 {sha(seal)}")


def reference(args):
    evidence = args.evidence.resolve(strict=True)
    seal = evidence / "candidate-freeze.json"
    frozen = json.loads(seal.read_text())
    root = Path(frozen["input_path"])
    verify_manifest(root, frozen["inputs"])
    verify_manifest(Path(frozen["source_path"]), frozen["source"])
    verify_manifest(evidence, frozen["files"])
    if "hall_catalogue_sha256" in frozen:
        require(sha(root / "hall-catalogue.json") == frozen["hall_catalogue_sha256"],
                "Hall catalogue changed after freezing the candidate")
    source = args.distribution.resolve(strict=True)
    executable = source / "iso"
    require(sha(executable) == ISO_SHA, "unexpected ISO reference binary")
    before = collect_hashes(source, [path for path in source.iterdir() if path.is_file() and not path.is_symlink()])
    report = {
        "candidate_freeze_sha256": sha(seal),
        "reference_started_utc": time.strftime("%FT%TZ", time.gmtime()),
        "reference_iso_sha256": ISO_SHA,
        "reference_directory": str(source),
        "before": before,
        "cases": {},
    }
    out = evidence / "reference"
    out.mkdir()
    work = args.work.resolve()
    work.mkdir()
    try:
        for name, case in frozen["cases"].items():
            if not case["positive"]:
                continue
            here = work / name
            here.mkdir()
            (here / "db").symlink_to(source, target_is_directory=True)
            trace = out / f"{name}.files.txt"
            cmd = ["strace", "-qq", "-e", "trace=open,openat,creat,rename,unlink", "-o", str(trace), str(executable)]
            env = ENV | {"ISODATA": "db/"}
            data = (root / case["input"]).read_bytes()
            require(hashlib.sha256(data).hexdigest() == frozen["inputs"][case["input"]],
                    f"{name}: reference input not equal to candidate input")
            result = subprocess.run(cmd, input=data, capture_output=True,
                                    cwd=here, env=env, timeout=90, check=False)
            save_response(out, name, result)
            # Cache files remain reference outputs. They never enter the candidate directory.
            native_caches = list(here.glob("i*.iso"))
            if native_caches:
                cache_snapshot = out / f"{name}.cache"
                cache_snapshot.mkdir()
                for file in native_caches:
                    shutil.copyfile(file, cache_snapshot / file.name)
            report["cases"][name] = {"input": case["input"], "command": cmd,
                                     "environment": env, "exit": result.returncode,
                                     "input_sha256": frozen["inputs"][case["input"]]}
    finally:
        after = collect_hashes(source, [path for path in source.iterdir() if path.is_file() and not path.is_symlink()])
        report["source_unchanged"] = before == after
        report["files"] = collect_hashes(evidence, [p for p in out.rglob("*") if p.is_file()])
        write_json(evidence / "reference-freeze.json", report)
        require(report["source_unchanged"], "official distribution changed during execution")
    print(f"Captured {len(report['cases'])} byte-matched native cases")


def main():
    parser = ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    local = sub.add_parser("candidate")
    for path in ("verification", "source", "checked", "release", "evidence", "work"):
        local.add_argument(path, type=Path)
    native = sub.add_parser("reference")
    for path in ("distribution", "evidence", "work"):
        native.add_argument(path, type=Path)
    args = parser.parse_args()
    if args.mode == "candidate":
        candidate(args)
    else:
        reference(args)


if __name__ == "__main__":
    main()
