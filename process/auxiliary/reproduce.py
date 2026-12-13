#!/usr/bin/env python3
"""Observe normal workflows of four fingerprinted ISOTROPY Linux executables."""

import argparse
from fractions import Fraction
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory


TARGET_SHA256 = {
    "findsym": "79b40ebd73ecb69997e94e6b9a90e9e51aeef21ca6a74a3f4862762af97cf198",
    "findsym_cifinput": "5864257abdced911b570749199e73a8b9bee1990ad3c9729d7a51917035b5209",
    "smodes": "22e746e6cac21c806f49f69172ad832fcfa7036db62df85594a7db199c692b3d",
    "comsubs": "dfd975245f877b4510a630db8108e702c906f04d2039e515cd7b4488472a48b7",
}
CALLS = {
    "findsym_cifinput": ("read_cifv_", "wyckoff_expand_"),
    "findsym": ("find_symmetry5_",),
    "smodes": ("generate_space_group_", "get_irreps_", "project_", "project_vector_"),
    "comsubs": ("generate_space_group_", "magic_strain_", "id_subgroup_"),
}
RUN_ENV = {
    "PATH": "/usr/bin:/bin",
    "LC_ALL": "C",
    "TZ": "UTC",
    "ISODATA": "db/",
    "DEBUGINFOD_URLS": "",
}
CIF = """data_aux_triclinic
_space_group_IT_number 2
_space_group_name_H-M_alt 'P -1'
_cell_length_a 4
_cell_length_b 5
_cell_length_c 6
_cell_angle_alpha 77
_cell_angle_beta 83
_cell_angle_gamma 71

loop_
_space_group_symop_id
_space_group_symop_operation_xyz
1 'x,y,z'
2 '-x,-y,-z'

loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
C1 C .11 .22 .31
O1 O .27 .16 .43
"""
SHIFTED = """!useKeyWords
!title
Triclinic inversion broken for one species
!latticeParameters
4 5 6 77 83 71
!atomCount
4
!atomType
C C O O
!atomPosition
.11 .22 .31
.89 .78 .69
.27 .16 .43
.83 .84 .57
"""
SMODES = """Cubic monatomic {}
221
4 4 4 90 90 90
1
Na a
1
{}
"""
COMSUBS = """Identical simple cubic
221
4 4 4 90 90 90
1
Na 0 0 0
221
4 4 4 90 90 90
1
Na 0 0 0
size 1
strain {} 1.1
neighbor 3.9
shuffle 0.2
"""
CASES = {
    "centrosymmetric.cif": CIF,
    "shifted.in": SHIFTED,
    "gamma.in": SMODES.format("Gamma", "GM"),
    "boundary.in": SMODES.format("zone boundary", "X"),
    "identical.in": COMSUBS.format("0.9"),
    "excluded.in": COMSUBS.format("1.05"),
}


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def source_inventory(source):
    wanted = sorted([*TARGET_SHA256, *[p.name for p in source.glob("data_*.txt")], "const.dat"])
    return {name: sha256(source / name) for name in wanted}


def matrix_det(rows):
    u, v, w = rows
    return (
        u[0] * (v[1] * w[2] - v[2] * w[1])
        - u[1] * (v[0] * w[2] - v[2] * w[0])
        + u[2] * (v[0] * w[1] - v[1] * w[0])
    )


def rows(text):
    return [tuple(map(Fraction, row.split())) for row in text.splitlines()]


def verify_cif(text):
    fields = dict(re.findall(r"^!(\w+)\s*\n(.*?)(?=^!|\Z)", text, re.M | re.S))
    direct = rows(".11 .22 .31\n.27 .16 .43")
    expected = [image for point in direct for image in (point, tuple((-x) % 1 for x in point))]
    require(rows(fields["atomPosition"].strip()) == expected, "CIF inversion orbit mismatch")
    require(fields["operatorCount"].strip() == "2", "CIF operator count mismatch")
    require(fields["atomCount"].strip() == "4", "CIF atom count mismatch")
    require(fields["atomType"].strip() == "2*C 2*O", "CIF species counts mismatch")
    require(rows(fields["unitCellBasisVectors"].strip()) == rows("1 0 0\n0 1 0\n0 0 1"), "nontrivial change of basis")
    return {"operators": 2, "expanded_atom_count": 4, "coordinates_exact_at_printed_precision": True}


def verify_findsym(text, expected):
    groups = re.findall(r"^Space Group:\s*(\d+)\b", text, re.M)
    require(groups == [str(expected)], f"FINDSYM groups {groups}, expected {expected}")
    return int(groups[0])


def verify_smodes(text, gamma):
    require(text.rstrip().endswith("End of output"), "SMODES output incomplete")
    blocks = re.split(r"^Irrep\s+", text, flags=re.M)[1:]
    require(len(blocks) == (1 if gamma else 2), "SMODES irrep count mismatch")
    result = {}
    for block in blocks:
        label = block.split()[0]
        count = int(re.search(r"Total number of modes:\s*(\d+)", block).group(1))
        cell = re.search(r"^Vectors defining superlattice\n((?:[^\n]+\n){3})", block, re.M).group(1)
        volume = abs(matrix_det(rows(cell)))
        require(volume == (64 if gamma else 128), "SMODES supercell volume mismatch")
        witnesses = re.findall(r"^\s*\d+\s+Na\s+([-.\d]+\s+[-.\d]+\s+[-.\d]+)[ \t]*$", block.split("Symmetry modes:")[1], re.M)
        amplitudes = [tuple(map(Fraction, line.split())) for line in witnesses]
        if gamma:
            require(count == 3 and "These include 3 translational modes" in block,
                    "monatomic Gamma displacement count mismatch")
            require(len(amplitudes) == 1 and any(amplitudes[0]), "Gamma representative missing")
        else:
            require("k vector X = (0,1/2,0)" in text and "translational modes" not in block,
                    "X unexpectedly has a uniform translation")
            require(len(amplitudes) == 2 and any(amplitudes[0])
                    and amplitudes[0] == tuple(-v for v in amplitudes[1]), "X displacement pair is not antiphase")
        result[label] = {"reported_number_of_modes": count, "supercell_volume_angstrom_cubed": int(volume),
                         "printed_amplitudes": [[str(x) for x in row] for row in amplitudes]}
    return result


def verify_comsubs(text, control):
    require(text.rstrip().endswith("done"), "COMSUBS output incomplete")
    groups = re.findall(r"^Common subgroup:\s*(\d+)\b", text, re.M)
    require(groups == ([] if control else ["221"]), f"COMSUBS unexpected groups: {groups}")
    if control:
        return {"candidate_count": 0}
    stretch = re.search(r"^Principal values of strain tensor:\s*(.*?)$", text, re.M).group(1)
    shuffle = re.search(r"^Maximum atomic shuffle:\s*(.*?)$", text, re.M).group(1)
    require(rows(stretch) == [(1, 1, 1)] and Fraction(shuffle) == 0, "COMSUBS identity deformation mismatch")
    require(re.search(r"^Broken bonds:\s*0 out of\s+6$", text, re.M), "COMSUBS broken-bond mismatch")
    return {"candidate_count": 1, "space_group": 221, "principal_stretches": [1, 1, 1], "shuffle": 0}


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def observe(source, out, working):
    logs = out / "runtime"
    logs.mkdir()
    seeds = out / "inputs"
    seeds.mkdir()
    traces = out / "debugger"
    traces.mkdir()
    working.joinpath("db").symlink_to(source, target_is_directory=True)
    before = source_inventory(source)
    require(all(before[name] == digest for name, digest in TARGET_SHA256.items()), "ELF identity mismatch")
    for filename, content in CASES.items():
        seeds.joinpath(filename).write_text(content, encoding="ascii")
        working.joinpath(filename).write_text(content, encoding="ascii")
    commands = {}

    def run(case, name, arg=None, stdin=None, expected_error=False):
        args = [str(source.joinpath(name))]
        if arg:
            args.append(arg)
        data = working.joinpath(stdin).read_bytes() if stdin else b""
        file_trace = logs / (case + ".files")
        trace_args = ["strace", "-qq", "-e", "trace=open,openat", "-o", str(file_trace)]
        result = subprocess.run([*trace_args, *args], input=data, cwd=working, env=RUN_ENV,
                                capture_output=True, timeout=20)
        logs.joinpath(case + ".stdout").write_bytes(result.stdout)
        logs.joinpath(case + ".stderr").write_bytes(result.stderr)
        db_reads = sorted(set(re.findall(r'"db/([^"]+)", O_RDONLY[^)]*\)\s+= [0-9]+',
                                        file_trace.read_text(encoding="ascii"))))
        require(set(db_reads) <= before.keys(), f"{case} used unregistered database data")
        commands[case] = {"executable": name, "argv": args[1:], "stdin": stdin,
                          "returncode": result.returncode, "successful_read_only_database_opens": db_reads}
        text = result.stdout.decode("ascii")
        require(result.returncode == 0, f"{case} returned {result.returncode}")
        require(not result.stderr, f"{case} wrote stderr")
        diagnostic = re.search(r"^\s*Error\b", text, re.I | re.M)
        require(bool(diagnostic) == expected_error, f"{case} diagnostic mismatch")
        return text

    cif = run("cif-to-keywords", "findsym_cifinput", arg="centrosymmetric.cif")
    cif_check = verify_cif(cif)
    working.joinpath("converted.in").write_text(cif, encoding="ascii")
    positive = verify_findsym(run("findsym-inversion", "findsym", arg="converted.in"), 2)
    negative = verify_findsym(run("findsym-shift", "findsym", arg="shifted.in"), 1)
    stdin = run("findsym-keywords-as-stdin", "findsym", stdin="converted.in", expected_error=True)
    require("Error reading lattice tolerance" in stdin, "unexpected diagnostic in routing control")
    gamma = verify_smodes(run("smodes-gamma", "smodes", stdin="gamma.in"), gamma=True)
    boundary = verify_smodes(run("smodes-boundary", "smodes", stdin="boundary.in"), gamma=False)
    identical = verify_comsubs(run("comsubs-identical", "comsubs", stdin="identical.in"), control=False)
    excluded = verify_comsubs(run("comsubs-excludes-identity", "comsubs", stdin="excluded.in"), control=True)

    operands = {
        "findsym_cifinput": "centrosymmetric.cif",
        "findsym": "converted.in",
        "smodes": "< gamma.in",
        "comsubs": "< identical.in",
    }
    witnesses = {}
    for target, callees in CALLS.items():
        disassembly = subprocess.run(["objdump", "-d", "--disassemble=MAIN__", str(source / target)],
                                     text=True, capture_output=True, check=True, timeout=20)
        selected = [line.strip() for line in disassembly.stdout.splitlines() if re.search(r"\bcall\b", line)
                    and any(f"<{symbol}>" in line for symbol in callees)]
        traces.joinpath(target + ".objdump.txt").write_text("\n".join(selected) + "\n", encoding="ascii")
        require(all(any(f"<{symbol}>" in line for line in selected) for symbol in callees),
                f"missing expected direct call instruction in {target}")
        script = ["set pagination off", "set confirm off", "set disable-randomization off"]
        for i, symbol in enumerate(callees, 1):
            script.extend([f"break {symbol}", "commands", "silent", f'printf "CALL {symbol} pc=%p\\n", $pc',
                           "bt 3", f"disable {i}", "continue", "end"])
        script.append(f"run {operands[target]} > inferior.stdout")
        script_name = target + ".gdb"
        traces.joinpath(script_name).write_text("\n".join(script) + "\n", encoding="ascii")
        command = ["gdb", "-q", "-nx", "-batch", "-iex", "set auto-load off", "-x",
                   str(traces / script_name), "--args", str(source / target)]
        trace = subprocess.run(command, cwd=working, env=RUN_ENV, input=b"", capture_output=True, timeout=30)
        trace_text = trace.stdout.decode("ascii")
        traces.joinpath(target + ".gdb.stdout").write_bytes(trace.stdout)
        traces.joinpath(target + ".gdb.stderr").write_bytes(trace.stderr)
        pcs = dict(re.findall(r"^CALL (\w+) pc=(0x[0-9a-f]+)$", trace_text, re.M))
        require(trace.returncode == 0 and "exited normally" in trace_text, f"{target} debugger did not finish")
        for symbol, pc in pcs.items():
            target_address = re.compile(rf"\b{int(pc, 16):x} <{symbol}>\s*$")
            require(any(target_address.search(line) for line in selected), f"{target}/{symbol} PC contradicts objdump")
        require(callees[0] in pcs, f"{target} did not reach {callees[0]}")
        actual_callers = {}
        caller_evidence = []
        for symbol, retaddr, caller in re.findall(
                r"^CALL (\w+) pc=0x[0-9a-f]+\n#0[^\n]*\n#1\s+(0x[0-9a-f]+) in (\w+) ", trace_text, re.M):
            caller_asm = subprocess.run(["objdump", "-d", f"--disassemble={caller}", str(source / target)],
                                        text=True, capture_output=True, check=True, timeout=20).stdout
            pattern = (rf"^\s*([0-9a-f]+):\s*((?:[0-9a-f]{{2}} )+)\s*\bcall\s+"
                       rf"[0-9a-f]+ <{symbol}>\s*$")
            matches = [m for m in re.finditer(pattern, caller_asm, re.M)
                       if int(m.group(1), 16) + len(bytes.fromhex(m.group(2))) == int(retaddr, 16)]
            require(len(matches) == 1, f"{target}/{symbol} lacks a matching actual call site")
            instruction = matches[0].group(0).strip()
            caller_evidence.append(f"{caller} -> {symbol}: {instruction}")
            actual_callers[symbol] = {"caller": caller, "instruction": f"0x{matches[0].group(1)}",
                                      "return_address": retaddr}
        require(actual_callers.keys() == pcs.keys(), f"{target} caller stack incomplete")
        traces.joinpath(target + ".observed-callers.objdump.txt").write_text(
            "\n".join(caller_evidence) + "\n", encoding="ascii")
        witnesses[target] = {"observed_entry_breakpoints": pcs, "observed_callers": actual_callers,
                             "direct_static_calls_without_runtime_hit": sorted(set(callees) - pcs.keys())}

    require(source_inventory(source) == before, "source bytes changed")
    write_json(out / "observations.json", {
        "input_sources": "Synthetic inputs in inputs/. Converted keywords are the unmodified stdout of findsym_cifinput.",
        "binary_and_database_sha256": before,
        "command_environment": RUN_ENV,
        "runtime_commands": commands,
        "findsym_cifinput": cif_check,
        "findsym": {"space_group_positive": positive, "space_group_perturbed": negative,
                    "keyword_stdin_diagnostic": "Error reading lattice tolerance"},
        "smodes": {"gamma": gamma, "boundary": boundary},
        "comsubs": {"identity": identical, "identity_excluded_by_minimum_stretch": excluded},
        "gdb_and_objdump": witnesses,
        "limits": "Checks concern one nonmagnetic triclinic CIF and simple cubic monatomic inputs. "
                  "Only the selected direct call sites, first observed callers and printed quantities are verified. "
                  "Checks do not establish full algorithm equivalence or general search completeness.",
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("isobyu", type=Path)
    parser.add_argument("new_output", type=Path)
    args = parser.parse_args()
    source = args.isobyu.resolve(strict=True)
    out = args.new_output.resolve()
    require(source.is_dir(), "isobyu must be a directory")
    require(not out.is_relative_to(source), "output must be external to the source")
    os.umask(0o077)
    out.mkdir()
    with TemporaryDirectory(prefix="scratch-", dir=out) as working:
        observe(source, out, Path(working))


if __name__ == "__main__":
    main()
