"""Recover bounded FMA4 ELF entries using a private SLEIGH overlay and Kuna."""

from argparse import ArgumentParser
from collections import Counter
from csv import DictReader
from gzip import compress
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import struct
import subprocess
from time import monotonic

FMA = {"vfmaddsd", "vfnmaddsd", "vfmsubsd"}
FATAL_WARNING = re.compile(r"bad.instruction|unimplemented|truncat|time.?out|memory.limit", re.I)


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def raw_elf_bytes(image, start, end):
    require(image[:6] == b"\x7fELF\x02\x01", "expected ELF64 little endian")
    offset = struct.unpack_from("<Q", image, 32)[0]
    length, count = struct.unpack_from("<HH", image, 54)
    for position in range(offset, offset + length * count, length):
        kind, flags, fileoff, addr, _, nbytes, _, _ = struct.unpack_from("<IIQQQQQQ", image, position)
        if kind == 1 and flags & 1 and addr <= start < end <= addr + nbytes:
            return image[fileoff + start - addr:fileoff + end - addr]
    raise ValueError("symbol is outside executable file-backed ELF sections")


def run_json(argv, env, raw_path):
    process = subprocess.run(argv, capture_output=True, timeout=65, env=env)
    raw_path.with_suffix(".stderr").write_bytes(process.stderr)
    raw_path.write_bytes(compress(process.stdout, mtime=0))
    if process.returncode:
        raise ValueError(f"{Path(argv[0]).name} {argv[1]} exit {process.returncode}")
    output = json.loads(process.stdout)
    require(not output.get("error"), str(output.get("error")))
    return output


def disassembly(path, start, end):
    result = subprocess.run(["objdump", "-d", "--wide", "-M", "intel",
        f"--start-address={start:#x}", f"--stop-address={end:#x}", str(path)],
        check=True, timeout=30, capture_output=True, text=True)
    fma = {}
    for line in result.stdout.splitlines():
        fields = line.strip().split("\t")
        if len(fields) < 3:
            continue
        assembly, _, comment = fields[2].partition("#")
        instruction = assembly.strip().split(maxsplit=1)
        if instruction and instruction[0] in FMA:
            operands = [part.strip().lower() for part in instruction[1].split(",")]
            target = re.match(r"\s*([0-9a-f]+)\s+<", comment)
            addr = int(fields[0].removesuffix(":"), 16)
            fma[addr] = (instruction[0], fields[1].replace(" ", ""), operands,
                         int(target.group(1), 16) if target else None)
    return fma


def verify_lift(instructions, start, end, expected, image_bytes):
    pc = start
    parsed_bytes = bytearray()
    checked = set()
    for item in instructions:
        require(item["address"] == pc, f"gap or overlap in lift at {pc:#x}")
        raw = bytes.fromhex(item["bytes"])
        require(len(raw) == item["size"], f"reported instruction width disagrees at {pc:#x}")
        parsed_bytes.extend(raw)
        parsed = item["mnemonic"].lower()
        if parsed in FMA or pc in expected:
            require(pc in expected, f"unmatched FMA4 lift at {pc:#x}")
            operation, instr_bytes, operands, displacement = expected[pc]
            require(parsed == operation and item["bytes"].lower() == instr_bytes,
                    f"FMA4 instruction disagrees with GNU decode at {pc:#x}")
            lifted_operands = [part.strip().lower() for part in item["operands"].split(",")]
            require(len(lifted_operands) == len(operands) == 4, f"expected four operands at {pc:#x}")
            for x, y in zip(lifted_operands, operands):
                if "[" in y:
                    require("[" in x and ("qword" in x), f"memory operand order/size disagrees at {pc:#x}")
                    if displacement is not None and "rip" in y:
                        require(f"[0x{displacement:x}]" in x, f"RIP-relative target disagrees at {pc:#x}")
                else:
                    require(x == y, f"register operand order disagrees at {pc:#x}: {x!r} != {y!r}")
            calls = [op for op in item["ops"] if op["opcode"] == "CALLOTHER"]
            require(len(calls) == 1 and calls[0]["output"]["size"] == 8 and
                    [operand["size"] for operand in calls[0]["inputs"][1:]] == [8, 8, 8],
                    f"expected one fused scalar primitive with three 64-bit inputs at {pc:#x}")
            upper = item["ops"][-1]
            require(upper["opcode"] == "INT_ZEXT" and upper["output"]["space"] == "register" and
                    upper["output"]["size"] == 64 and upper["inputs"] == [calls[0]["output"]],
                    f"expected whole-vector result zero extension at {pc:#x}")
            checked.add(pc)
        pc += item["size"]
    require(pc == end and parsed_bytes == image_bytes, "decoder did not reproduce the exact ELF symbol bytes")
    require(checked == set(expected) and checked, "FMA4 decode coverage does not match GNU witness")


def recover(kuna, path, output, env, row, image, target_sha):
    address = int(row["address"], 16)
    end = address + int(row["elf_size"])
    span = f"{address:#x}-{end:#x}"
    name = next(alias for alias in row["elf_names"].split("|") if "fma4" in alias.lower())
    key = f"{row['binary']}-{address:#x}"
    raw = output / "raw"
    bound = f"{span}={name}"
    indexed = raw_elf_bytes(image, address, end)
    record = {"binary": row["binary"], "address": f"{address:#x}", "end_exclusive": f"{end:#x}",
              "elf_name": name, "elf_sha256": target_sha, "function_size": len(indexed),
              "elf_function_bytes_sha256": sha256(indexed).hexdigest(), "status": "unresolved"}
    try:
        expected = disassembly(path, address, end)
        lift_cmd = [str(kuna), "raw-pcode", str(path), span, "--addr", "--count", "4096",
                    "--bytes", str(len(indexed)), "--json"]
        decompile_cmd = [str(kuna), "decompile", str(path), f"{address:#x}", "--addr",
                         "--define-function", bound, "--json", "--mode", "reliable",
                         "--max-fn-seconds", "30", "--max-fn-memory", "512"]
        record["commands"] = [lift_cmd, decompile_cmd]
        lift = run_json(lift_cmd, env, raw / f"{key}-pcode.json.gz")
        require(not lift["truncated"] and lift["start"] == address and lift["end"] == end,
                "p-code range changed or incomplete")
        verify_lift(lift["instructions"], address, end, expected, indexed)
        decompiled = run_json(decompile_cmd, env, raw / f"{key}-kuna.json.gz")
        function, = decompiled["functions"]
        require(function["name"] == name and function["address"] == address and
                function["size"] == len(indexed) and not function["error"] and not function.get("interior_to"),
                "decompiler returned another symbol or extent")
        code = function["code"]
        warnings = [w["kind"] for w in function["warnings"]]
        require(code and "amd_fma4_" in code and "halt_" not in code and
                all(not FATAL_WARNING.search(kind) for kind in warnings),
                "decompiler reported incomplete instruction/flow or failed to emit FMA4 intrinsic")
        require(all(address <= x < end for mapping in function["line_mappings"] for x in mapping["addresses"]),
                "decompiler line mapping escaped the ELF extent")
        pseudo = output / "pseudocode" / f"{key}.c"
        text = ("/* Independently generated in WSL with Kuna 1.1000 and an AMD FMA4 SLEIGH overlay.\n"
                f"   {row['binary']} {bound}; ELF SHA-256 {target_sha}.\n"
                "   amd_fma4_* is one fused f64 operation represented as an opaque intrinsic.\n"
                "   Floating-point exception/status effects and inferred C types remain unverified. */\n" + code)
        pseudo.write_text(text, encoding="utf-8")
        record.update({"status": "recovered", "artifact_kind": "kuna_fma4_pseudocode",
                       "path": pseudo.relative_to(output).as_posix(),
                       "artifact_sha256": sha256(pseudo.read_bytes()).hexdigest(),
                       "instruction_count": len(lift["instructions"]), "fma4_instruction_count": len(expected),
                       "gnu_lift_bytes_and_operand_order_agree": True,
                       "decompiler_warnings": dict(Counter(warnings))})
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
    bound_source = args.source.resolve(strict=True)
    specs = args.specs.resolve(strict=True)
    engine = args.kuna.resolve(strict=True)
    output = args.output.resolve()
    output.mkdir()
    (output / "raw").mkdir()
    (output / "pseudocode").mkdir()
    coverage = json.loads((args.frozen_results / "coverage.json").read_text())
    with (args.frozen_results / "function-index.tsv").open() as handle:
        rows = [row for row in DictReader(handle, delimiter="\t") if row["ghidra_status"] == "failed"
                and row["artifact_kind"] == "elf_disassembly" and "fma4" in row["elf_names"].lower()]
    require(rows, "missing frozen FMA4 targets")
    targets = {row["binary"]: (bound_source / row["binary"]).read_bytes() for row in rows}
    hashes = {target: sha256(image).hexdigest() for target, image in targets.items()}
    require(all(hashes[name] == coverage[name]["target_sha256"] for name in targets),
            "target fingerprints differ from frozen WSL ELF inventory")
    env = {**os.environ, "KUNA_SPECS": str(specs / "x86/data/languages")}
    results = []
    since = monotonic()
    for row in rows:
        name = row["binary"]
        item = recover(engine, bound_source / name, output, env, row, targets[name], hashes[name])
        print(name, item["address"], item["status"], item.get("fma4_instruction_count", item.get("reason")), flush=True)
        results.append(item)
    require(all(sha256((bound_source / name).read_bytes()).hexdigest() == hashes[name] for name in targets),
            "source ELF changed")
    report = {"provider": subprocess.check_output([str(engine), "--version"], text=True).strip(),
              "provider_sha256": sha256(engine.read_bytes()).hexdigest(), "overlay": json.loads((specs / "build.json").read_text()),
              "elapsed_seconds": round(monotonic() - since, 3), "results": results,
              "counts": dict(Counter(item["status"] for item in results))}
    (output / "summary.json").write_text(json.dumps(report, indent=2) + "\n")
    print(report["counts"])


if __name__ == "__main__":
    main()
