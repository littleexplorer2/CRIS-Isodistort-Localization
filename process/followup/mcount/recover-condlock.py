"""Recover bounded conditional-LOCK libc routines using the WSL analysis overlay."""

from argparse import ArgumentParser
from collections import Counter
from csv import DictReader
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import runpy
import subprocess

# Shared fail-closed readers for original executable bytes and tool output.
SHARED = runpy.run_path(str(Path(__file__).with_name("recover-fma4.py")))
require = SHARED["require"]
run_json = SHARED["run_json"]
raw_elf_bytes = SHARED["raw_elf_bytes"]
FATAL_WARNING = SHARED["FATAL_WARNING"]

# Width and old-value/write-back ABI follow AMD's INC and XADD definitions.
RIP_OPS = {bytes.fromhex("f0 ff 05"), bytes.fromhex("f0 0f c1 05")}
REGISTER_OPS = {
    bytes.fromhex("f0 41 0f c1 12"): "XADD32",
    bytes.fromhex("f0 ff 46"): "INC32",
}
BRANCH = re.compile(r"^((?:call|j[a-z]+))\s+([a-f0-9]+)(?:\s|$)")


def gnu_disassemble(target, first=None, last=None):
    selection = [] if first is None else [f"--start-address={first:#x}", f"--stop-address={last:#x}"]
    proc = subprocess.run(["objdump", "-d", "--wide", "-M", "intel", *selection, str(target)],
                          check=True, capture_output=True, text=True, timeout=40)
    chosen = {}
    for line in proc.stdout.splitlines():
        fields = line.strip().split("\t")
        if len(fields) >= 3:
            chosen[int(fields[0].removesuffix(":"), 16)] = (
                bytes.fromhex(fields[1]), fields[2].partition("#")[0].strip())
    return chosen


def verify_original_pairs(target, start, end):
    original = gnu_disassemble(target, start, end)
    records = {}
    for address, (raw, name) in original.items():
        if not name.startswith("lock "):
            continue
        old = address - 2
        skip_prefix = address + 1
        next_instruction = address + len(raw)
        require(original[old][0] == b"\x74\x01" and
                int(BRANCH.match(original[old][1]).group(2), 16) == skip_prefix,
                "selected lock was not guarded by a verified short JZ over the prefix")
        plain, unguarded = gnu_disassemble(target, skip_prefix, next_instruction)[skip_prefix]
        require(plain == raw[1:] and unguarded.split() == name.removeprefix("lock ").split(),
                "prefix-entry instruction not equivalent to the explicit unlocked form")
        rip = next((prefix for prefix in RIP_OPS if raw.startswith(prefix)), None)
        register = next((tag for prefix, tag in REGISTER_OPS.items() if raw.startswith(prefix)), None)
        require((rip is not None) != (register is not None), "unsupported conditional LOCK encoding")
        kind = "XADD32" if "xadd" in name else "INC32"
        require(kind == register if not rip else True, "width/mnemonic check")
        rip_destination = next_instruction + int.from_bytes(raw[-4:], "little", signed=True) if rip else None
        if rip:
            require(len(raw) == len(rip) + 4, "RIP-relative displacement not 32 bits")
        records[old] = {"kind": kind, "pair_start": f"{old:#x}", "locked_start": f"{address:#x}",
                        "unlocked_start": f"{skip_prefix:#x}", "join": f"{next_instruction:#x}",
                        "bytes": (b"\x74\x01" + raw).hex(), "rip_destination": rip_destination,
                        "unlocked_assembly": unguarded}
    require(records, "no conditional locked forms observed")
    for src, (_, text) in original.items():
        if text.startswith(("jmp ", "call ")):
            require(BRANCH.match(text), "indirect transfer in selected routine was not analyzed")
    body_branch_hits = []
    for src, (_, text) in gnu_disassemble(target).items():
        branch = BRANCH.match(text)
        if not branch:
            continue
        dest = int(branch.group(2), 16)
        for pc, record in records.items():
            if pc < dest < int(record["join"], 16):
                require(src == pc and dest == int(record["unlocked_start"], 16),
                        f"another direct branch enters a fused pair interior at {dest:#x}")
                body_branch_hits.append((src, dest))
    require({src for src, dest in body_branch_hits} == set(records),
            "full GNU disassembly did not corroborate every offcut JZ")
    return records


def verify_lift(lift, start, end, image_bytes, expected):
    require(not lift["truncated"] and lift["start"] == start and lift["end"] == end,
            "p-code range changed or incomplete")
    pc = start
    checked = set()
    observed_bytes = bytearray()
    for item in lift["instructions"]:
        raw = bytes.fromhex(item["bytes"])
        require(item["address"] == pc and len(raw) == item["size"], "decoder address/width gap")
        observed_bytes += raw
        if item["mnemonic"].startswith("ANALYSIS_CONDLOCK_") or pc in expected:
            want = expected[pc]
            require(item["mnemonic"] == "ANALYSIS_CONDLOCK_" + want["kind"] and
                    item["bytes"] == want["bytes"], "fused instruction does not match the original pair")
            call, = [op for op in item["ops"] if op["opcode"] == "CALLOTHER"]
            pointer, delta, zf = call["inputs"][1:]
            require(call["output"]["size"] == 4 and pointer["size"] == 8 and
                    delta["size"] == 4 and zf == {
                        "space": "register", "offset": 518, "offset_hex": "0x206", "size": 1},
                    "fetch-add argument/result width or ZF input differs")
            if want["rip_destination"] is not None:
                require(pointer["space"] == "const" and pointer["offset"] == want["rip_destination"],
                        "misresolved RIP-relative memory address")
            elif want["kind"] == "XADD32":
                require(pointer["space"] == "register" and pointer["offset"] == 144 and "r10" in item["operands"].lower(),
                        "wrong R10 memory pointer")
            else:
                require(pointer["space"] == "unique" and "rsi" in item["operands"].lower(), "wrong RSI-based pointer")
            written_carry = any(op.get("output") and op["output"]["space"] == "register" and
                                op["output"]["offset"] == 512 for op in item["ops"])
            if want["kind"] == "INC32":
                require(delta["space"] == "const" and delta["offset"] == 1 and not written_carry,
                        "INC width/delta/CF preservation disagrees")
            else:
                value_register = item["ops"][-1]
                require(written_carry and value_register["opcode"] == "INT_ZEXT" and
                        value_register["inputs"] == [call["output"]] and
                        value_register["output"]["space"] == "register" and
                        value_register["output"]["size"] == 8 and
                        value_register["output"]["offset"] == (0 if want["rip_destination"] is not None else 16),
                        "XADD old-memory result or CF was not lifted into the declared register")
            checked.add(pc)
        pc += item["size"]
    require(pc == end and observed_bytes == image_bytes and checked == set(expected),
            "decoder bytes or guarded-pair count mismatch")


def verify_code(function, start, end, name, expected):
    require(function["name"] == name and function["address"] == start and
            function["size"] == end - start and not function["error"] and not function.get("interior_to"),
            "Kuna returned another symbol or extent")
    code = function["code"]
    warnings = [w["kind"] for w in function["warnings"]]
    require(code and "halt_" not in code and all(not FATAL_WARNING.search(kind) for kind in warnings),
            "Kuna code has an unsupported or truncated branch")
    lines = code.splitlines()
    addresses = {m["line_number"]: set(m["addresses"]) for m in function["line_mappings"]}
    require(all(start <= addr < end for hit in addresses.values() for addr in hit),
            "Kuna line mapping escaped the ELF extent")
    rendered = {}
    for i, line in enumerate(lines, 1):
        if "x86_condlock_fetchadd_u32(" in line:
            original, = addresses[i] & set(expected)
            require(line.count("x86_condlock_fetchadd_u32(") == 1, "multiple updates in a single mapped line")
            rendered.setdefault(original, []).append(i)
    require(set(rendered) == set(expected), "code omitted a verified fetch-add")
    for site, occurrences in rendered.items():
        if len(occurrences) > 1:
            require(all(lines[line].strip() == "return;" for line in occurrences),
                    "rendered duplicates are not in disjoint immediate-return paths")
    return code, warnings, {f"{addr:#x}": linenos for addr, linenos in rendered.items()}


def recover(kuna, target, options, env, row, target_sha):
    start = int(row["address"], 16)
    end = start + int(row["elf_size"])
    span = f"{start:#x}-{end:#x}"
    name = row["elf_names"]
    key = f"{row['binary']}-{start:#x}"
    raw = options / "raw"
    payload = raw_elf_bytes(target.read_bytes(), start, end)
    record = {"binary": row["binary"], "address": f"{start:#x}", "end_exclusive": f"{end:#x}",
              "elf_name": name, "elf_sha256": target_sha, "function_size": len(payload),
              "elf_function_bytes_sha256": sha256(payload).hexdigest(), "status": "unresolved"}
    try:
        gnu = verify_original_pairs(target, start, end)
        lift_argv = [str(kuna), "raw-pcode", str(target), span, "--addr", "--count", "4096",
                     "--bytes", str(len(payload)), "--json"]
        decompile_argv = [str(kuna), "decompile", str(target), f"{start:#x}", "--addr",
                          "--define-function", f"{span}={name}", "--json", "--mode", "reliable",
                          "--option", "returndup", "off", "--max-fn-seconds", "30", "--max-fn-memory", "512"]
        record["commands"] = [lift_argv, decompile_argv]
        lift = run_json(lift_argv, env, raw / f"{key}-pcode.json.gz")
        verify_lift(lift, start, end, payload, gnu)
        result = run_json(decompile_argv, env, raw / f"{key}-kuna.json.gz")
        function, = result["functions"]
        text, warnings, site_map = verify_code(function, start, end, name, gnu)
        pseudo = options / "pseudocode" / f"{key}.c"
        pseudo.write_text("/* Independently generated in WSL with Kuna 1.1000 and an x86 conditional-LOCK overlay.\n"
                          f"   {row['binary']} {span}={name}; ELF SHA-256 {target_sha}.\n"
                          "   x86_condlock_fetchadd_u32(ptr, delta, skip_lock) performs one update and\n"
                          "   returns the prior value. It is LOCK atomic when skip_lock is false.\n"
                          "   The original ELF bytes and the C-like renderer's types remain distinct. */\n"
                          + text, encoding="utf-8")
        record.update({"status": "recovered", "artifact_kind": "kuna_condlock_pseudocode",
                       "path": pseudo.relative_to(options).as_posix(),
                       "artifact_sha256": sha256(pseudo.read_bytes()).hexdigest(),
                       "instruction_count": len(lift["instructions"]), "validated_pairs": list(gnu.values()),
                       "printed_site_line_mappings": site_map, "decompiler_warnings": dict(Counter(warnings))})
    except (ValueError, KeyError, subprocess.SubprocessError) as error:
        record["reason"] = str(error)
    return record


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("frozen_results", type=Path)
    parser.add_argument("specs", type=Path)
    parser.add_argument("kuna", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    source = args.source.resolve(strict=True)
    specs = args.specs.resolve(strict=True)
    engine = args.kuna.resolve(strict=True)
    output = args.output.resolve()
    output.mkdir()
    (output / "raw").mkdir()
    (output / "pseudocode").mkdir()
    coverage = json.loads((args.frozen_results / "coverage.json").read_text())
    with (args.frozen_results / "function-index.tsv").open() as stream:
        plan = [row for row in DictReader(stream, delimiter="\t") if row["ghidra_status"] == "failed"
                and row["artifact_kind"] == "elf_disassembly" and row["elf_names"] == "_dl_mcount"]
    require(plan, "missing frozen conditional-LOCK targets")
    env = {**os.environ, "KUNA_SPECS": str(specs / "x86/data/languages")}
    rows = []
    for row in plan:
        path = source / row["binary"]
        expected = coverage[row["binary"]]["target_sha256"]
        require(sha256(path.read_bytes()).hexdigest() == expected, f"unidentified target {path.name}")
        outcome = recover(engine, path, output, env, row, expected)
        require(sha256(path.read_bytes()).hexdigest() == expected, f"target changed {path.name}")
        print(row["binary"], row["address"], outcome["status"],
              len(outcome["validated_pairs"]) if outcome["status"] == "recovered" else outcome["reason"], flush=True)
        rows.append(outcome)
    report = {"provider": subprocess.check_output([str(engine), "--version"], text=True).strip(),
              "provider_sha256": sha256(engine.read_bytes()).hexdigest(), "overlay": json.loads((specs / "build.json").read_text()),
              "results": rows, "counts": dict(Counter(row["status"] for row in rows))}
    (output / "summary.json").write_text(json.dumps(report, indent=2) + "\n")
    print(report["counts"])


if __name__ == "__main__":
    main()
