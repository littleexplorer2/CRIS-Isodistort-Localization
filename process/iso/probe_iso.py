"""Trace valid ISO CLI queries in a fresh Linux work directory."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import file_digest
from pathlib import Path
import json
import re
import shutil
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "results"))
from phase_lattice import audit_basis


SHA256 = "242b2c6ef93b00007d580eef27a4540018d94467e52e9a0cb81c4c835b37ddc8"
GROUP_ROW = re.compile(
    r"^\**\s*(\d+)\s+(\S+)\s+(\S+)\s+(\([^)]*\),?\([^)]*\),?\([^)]*\))\s+(\([^)]*\))\s*$"
)
CACHE_OPEN = re.compile(r'"(?:\./|cache/)(i[0-9]+\.iso)"')
TRACE = re.compile(r"^\**ISO_ROUTE (\w+) (0x[0-9a-f]+) (0x[0-9a-f]+)$", re.MULTILINE)
SYMBOLS = [
    "MAIN__", "isotropy_display_isotropy_", "get_isotropy_file_", "get_isotropy_filename_",
    "get_isotropy_", "is_k_special_", "get_irreps_", "orderparam_to_subgroup_",
    "subgroup_to_orderparam_", "id_subgroup_", "find_subgroups2_",
]


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def cache_state(path):
    return {p.name: digest(p) for p in sorted(path.glob("i[0-9]*.iso"))}


def commands(group, irrep, k=None, prompt_answer=None):
    lines = [f"VALUE PARENT {group}", f"VALUE IRREP {irrep}"]
    if k is not None:
        lines.append(f"VALUE KVALUE 3,{k}")
    lines += ["SHOW SUBGROUP", "SHOW DIRECTION", "SHOW BASIS", "SHOW ORIGIN", "DISPLAY ISOTROPY"]
    if prompt_answer is not None:
        lines.append(prompt_answer)
    lines.append("QUIT")
    return "\n".join(lines) + "\n"


def rows(output):
    records = []
    for line in output.splitlines():
        match = GROUP_ROW.fullmatch(line)
        if match:
            number, label, direction, basis, origin = match.groups()
            triples = re.findall(r"\(([^()]*)\)", basis + origin)
            vectors = [tuple(Fraction(x) for x in triple.split(",")) for triple in triples]
            records.append((int(number), label, direction, vectors[:3], vectors[3]))
    return records


def require(condition, description):
    if not condition:
        raise AssertionError(description)


def run_iso(target, cwd, artifacts, label, text, debugger=None, use_cache_directory=False):
    cwd.mkdir(exist_ok=True)
    database = cwd / "db"
    if not database.exists():
        database.symlink_to(target.parent, target_is_directory=True)
    cache = cwd
    env = {"PATH": "/usr/bin:/bin", "LC_ALL": "C", "ISODATA": "db/"}
    if use_cache_directory:
        cache = cwd / "cache"
        cache.mkdir(exist_ok=True)
        env["ISOPWD"] = "cache/"
    before = cache_state(cache)
    evidence = artifacts / label
    evidence.mkdir()
    (evidence / "commands.in").write_text(text, encoding="ascii")
    if debugger:
        (cwd / "commands.in").write_text(text, encoding="ascii")
        argv = ["gdb", "-nx", "-nh", "-batch", "-x", str(debugger), "--args", str(target)]
    else:
        argv = [
            "strace", "-qq", "-e", "trace=open,openat,creat,rename,unlink",
            "-o", str(evidence / "files.txt"), str(target),
        ]
    outcome = subprocess.run(
        argv, cwd=cwd, env=env, input=text, capture_output=True, text=True,
        timeout=60, check=False,
    )
    (evidence / "stdout.txt").write_text(outcome.stdout, encoding="utf-8")
    (evidence / "stderr.txt").write_text(outcome.stderr, encoding="utf-8")
    after = cache_state(cache)
    record = {
        "argv": argv, "cwd": str(cwd), "env": env, "returncode": outcome.returncode,
        "cache_before": before, "cache_after": after,
    }
    (evidence / "execution.json").write_text(json.dumps(record, indent=2) + "\n")
    require(outcome.returncode == 0, f"{label}: exit {outcome.returncode}")
    require("Version 9.6.1" in outcome.stdout, f"{label}: banner")
    require("Syntax error" not in outcome.stdout, f"{label}: syntax error")
    return outcome.stdout, cache, before, after


def read_cache_header(cache, slot, k):
    fields = (cache / slot).read_text(encoding="ascii").splitlines()
    require(fields[0].startswith("Space Group 2, Irrep GP1, kparam "), "cache description")
    integers = tuple(map(int, fields[1].split()))
    require(len(integers) == 4, "cache rational header width")
    require(tuple(Fraction(x, integers[3]) for x in integers[:3]) == k, "cache header mismatch")
    require(fields[-1] == "done", "cache completion sentinel")
    return integers


def exact_lattices(output, k):
    certificates = []
    for group, label, direction, basis, origin in rows(output):
        require(all(x.denominator == 1 for column in basis for x in column), "noninteger translation")
        certificate = audit_basis(k, [[int(x) for x in column] for column in basis])
        require(certificate["spans_kernel"], f"{group} {direction}: incorrect translation lattice")
        certificates.append({"group": group, "label": label, "direction": direction,
                             "origin": [str(x) for x in origin], **certificate})
    require(len(certificates) >= 2, "incomplete triclinic subgroup output")
    return certificates


def debugger_script(path):
    commands = [
        "set pagination off", "set confirm off", "set debuginfod enabled off",
        "set auto-load off", "set disable-randomization off", "set print thread-events off",
    ]
    for name in SYMBOLS:
        commands += [
            f"break *{name}", "commands", "  silent",
            f'  printf "ISO_ROUTE {name} %#lx %#lx\\n", $pc, *(unsigned long *)$rsp',
            "  continue", "end",
        ]
    path.write_text("\n".join(commands + ["run < commands.in", ""]), encoding="ascii")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="fresh Linux distribution directory")
    parser.add_argument("work", type=Path, help="new work directory for native runs")
    parser.add_argument("output", type=Path, help="new evidence directory")
    opts = parser.parse_args()
    target = (opts.source / "iso").resolve(strict=True)
    require(digest(target) == SHA256, "probe symbols are bound to the tested iso fingerprint")
    work, out = opts.work.resolve(), opts.output.resolve()
    work.mkdir()
    out.mkdir()
    # Fixed hypotheses and stimuli. Inputs do not use native computed results.
    a = "1/3,1/5,1/7"
    b = "1/3,1/3,1/5"
    ka, kb = (tuple(Fraction(x) for x in vector.split(",")) for vector in (a, b))
    gamma = commands(221, "GM4-")
    aa = commands(2, "GP1", a)
    bb = commands(2, "GP1", b)
    cold_a = commands(2, "GP1", a, "")
    cold_b = commands(2, "GP1", b, "")

    text, _, before, after = run_iso(target, work / "gamma", out, "gamma", gamma)
    require("cannot be found" not in text and not before and not after, "Gamma unexpectedly used a local cache")
    gamma_rows = rows(text)
    require(len(gamma_rows) == 6, "Gamma table witness")
    denied, _, before, after = run_iso(
        target, work / "shared", out, "declined", commands(2, "GP1", a, "n"),
    )
    require(not before and not after and "Quit display" in denied and not rows(denied), "decline control")

    first, cache, before, after = run_iso(target, work / "shared", out, "a_cold", cold_a)
    require(not before and len(after) == 1 and "Adding data base" in first, "A cold path")
    slot_a = next(iter(after))
    header_a = read_cache_header(cache, slot_a, ka)
    warm, _, before, after = run_iso(target, work / "shared", out, "a_warm", aa)
    require(before == after and rows(warm) == rows(first) and "Adding data base" not in warm, "A warm path")

    second, cache, before, after = run_iso(target, work / "shared", out, "b_cold", cold_b)
    require(len(before) == 1 and len(after) == 2 and "Adding data base" in second, "B cold path")
    require(before[slot_a] == after[slot_a], "A cache content overwritten")
    slot_b = next(name for name in after if name != slot_a)
    header_b = read_cache_header(cache, slot_b, kb)
    for label, cmd, expected, slot in (
        ("a_again", aa, first, slot_a), ("b_warm", bb, second, slot_b),
        ("a_equivalent", commands(2, "GP1", "2/6,3/15,2/14"), first, slot_a),
    ):
        answer, _, before, after = run_iso(target, work / "shared", out, label, cmd)
        accessed = CACHE_OPEN.findall((out / label / "files.txt").read_text())
        require(before == after and rows(answer) == rows(expected), f"{label}: incorrect reuse")
        require(accessed and accessed[-1] == slot and "Adding data base" not in answer, f"{label}: wrong slot")

    (out / "cache_files").mkdir()
    for slot in (slot_a, slot_b):
        shutil.copyfile(cache / slot, out / "cache_files" / slot)
    alone, cache, before, after = run_iso(
        target, work / "b_first", out, "b_first", cold_b, use_cache_directory=True,
    )
    require(not before and set(after) == {slot_a}, "B in a fresh directory did not reuse the first slot name")
    require(rows(alone) == rows(second), "ISOPWD changed B scientific output")
    require(read_cache_header(cache, slot_a, kb) == header_b, "fresh slot named like A has wrong payload")
    custom_trace = (out / "b_first" / "files.txt").read_text()
    require(f'"cache/{slot_a}"' in custom_trace, "ISOPWD was not observed for the selected slot")

    gdb_script = out / "route.gdb"
    debugger_script(gdb_script)
    route_results = {}
    debugs = [
        ("trace_gamma", "gdb_gamma", gamma, rows(text), False),
        ("trace_a_cold", "gdb_cache", cold_a, rows(first), True),
        ("trace_a_warm", "gdb_cache", aa, rows(warm), False),
    ]
    for label, directory, cmd, expected_rows, calculated in debugs:
        response, _, _, _ = run_iso(target, work / directory, out, label, cmd, debugger=gdb_script)
        hits = TRACE.findall(response)
        # GDB messages can follow the interactive prompt, which has no trailing newline.
        require(rows(response) == expected_rows, f"{label}: breakpoint run changed subgroup output")
        require(any(name == "isotropy_display_isotropy_" for name, _, _ in hits), f"{label}: no display hit")
        history = [name for name, _, _ in hits]
        require(("get_isotropy_" in history) == calculated, f"{label}: search dispatch mismatch")
        if calculated:
            require("get_isotropy_filename_" in history and "get_isotropy_file_" in history, "cache route")
        route_results[label] = hits

    # The output basis must span the kernel, not merely lie in it or have the right index.
    check_wrong_index = audit_basis(kb, [[3, 0, 0], [0, 3, 0], [0, 0, 5]])
    check_wrong_residue = audit_basis(kb, [[1, 0, 0], [0, 3, 0], [0, 0, 5]])
    require(not check_wrong_index["spans_kernel"] and not any(check_wrong_index["residues"]), "index control")
    require(not check_wrong_residue["spans_kernel"] and abs(check_wrong_residue["determinant"]) == 15, "residue control")

    result = {
        "iso_sha256": SHA256, "gamma_rows": gamma_rows,
        "phase_lattices": {"a": exact_lattices(first, ka), "b": exact_lattices(second, kb)},
        "negative_controls": {"proper_sublattice": check_wrong_index, "wrong_column": check_wrong_residue},
        "cache": {"first_slot": slot_a, "second_slot": slot_b, "a_header": header_a, "b_header": header_b,
                  "same_a_reused_after_b": True, "equivalent_fractions_reused_a": True,
                  "custom_isopwd_b_first_slot": slot_a, "declined_without_creation": True},
        "actual_breakpoints": route_results,
    }
    (out / "findings.json").write_text(json.dumps(result, indent=2, default=str) + "\n")
    print(f"{len(gamma_rows)} Gamma rows; 2 rational kernels; 9 process cases and 3 GDB traces checked")


if __name__ == "__main__":
    main()
