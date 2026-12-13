"""Recover out-of-span cold tails as bounded x86-64 machine-state pseudocode."""

from argparse import ArgumentParser
import csv
import json
from pathlib import Path
import re
import subprocess

from recover_cold import hash_bytes, load_slice


MOVE_CONSTANT = bytes.fromhex("b8 00 01 00 00")
COUNT_AND_SUM = bytes.fromhex(
    "8b 70 08 48 8b 08 48 8b 52 20 bf 02 00 00 00 49 83 c4 08 83 c6 01 "
    "48 39 fa 48 0f 42 d7 48 01 d1 49 8b 14 24 48 85 d2 75 dd 89 70 08 48 89 08"
)
LINE = re.compile(r"^\s*([a-f0-9]+):\t((?:[a-f0-9]{2} )+)\s*\t(\S.*)$")


def lift(machine, address):
    """Return a checked fragment description and its single jump target."""
    prefix, jump = machine[:-5], machine[-5:]
    if not jump or jump[0] != 0xE9:
        raise ValueError("expected a signed x86-64 JMP rel32 at the boundary")
    tail = address + len(machine) + int.from_bytes(jump[1:], "little", signed=True)
    if prefix == MOVE_CONSTANT:
        return {
            "kind": "constant_then_tail",
            "tail": tail,
            "body": "    s.RAX = 256;  // 32-bit write to EAX zero-extends; flags are preserved.",
            "loop_edge": None,
            "instructions": 2,
        }
    if prefix == COUNT_AND_SUM:
        jne = next(pos for pos in range(len(prefix)) if prefix[pos:pos+2] == b"\x75\xdd")
        loop = address + jne + 2 + int.from_bytes(prefix[jne+1:jne+2], "little", signed=True)
        if loop != address + 6:
            raise ValueError("unexpected cold loop entry")
        body = """    s.RSI = load_u32(s.RAX + 8);   // Zero-extends the 32-bit counter.
    s.RCX = load_u64(s.RAX);
    do {
        s.RDX = load_u64(s.RDX + 32);
        s.RDI = 2;
        s.R12 = uint64(s.R12 + 8);
        s.RSI = uint32(s.RSI + 1);
        s.RDX = unsigned_max_64(s.RDX, s.RDI);
        s.RCX = uint64(s.RCX + s.RDX);
        s.RDX = load_u64(s.R12);
    } while (s.RDX != 0);
    store_u32(s.RAX + 8, s.RSI);
    store_u64(s.RAX, s.RCX);
    s.ZF = 1; s.PF = 1; s.SF = 0; s.CF = 0; s.OF = 0;
    s.AF = undefined;  // Last flag-writing instruction is TEST RDX,RDX with RDX == 0."""
        return {"kind": "count_sum_and_tail", "tail": tail, "body": body,
                "loop_edge": (address + jne, loop), "instructions": 15}
    raise ValueError("instruction signature disagrees with the validated scalar fragment shapes")


def check_listing(source, address, machine, result):
    argv = ["objdump", "-d", "--wide", f"--start-address={address:#x}",
            f"--stop-address={address+len(machine):#x}", str(source)]
    raw = subprocess.check_output(argv, text=True)
    lines = [LINE.fullmatch(line) for line in raw.splitlines()]
    ops = [(int(m[1], 16), bytes.fromhex(m[2]), m[3]) for m in lines if m]
    if len(ops) != result["instructions"]:
        raise ValueError("objdump instruction count differs")
    cursor = address
    for where, payload, _ in ops:
        if where != cursor:
            raise ValueError("objdump instruction addresses are not contiguous at the ELF start")
        cursor += len(payload)
    if b"".join(payload for _, payload, _ in ops) != machine:
        raise ValueError("objdump byte stream differs from executable PT_LOAD slice")
    if not re.match(rf"jmp\s+0*{result['tail']:x}\s", ops[-1][2]):
        raise ValueError("the displayed outer jump disagrees with its encoded relative destination")
    if result["loop_edge"] is not None:
        branch, target = result["loop_edge"]
        if not any(where == branch and re.match(rf"jne\s+0*{target:x}\s", asm) for where, _, asm in ops):
            raise ValueError("the displayed loop edge disagrees with its encoded relative destination")
    return raw


def controls():
    constant = MOVE_CONSTANT + b"\xe9" + (123).to_bytes(4, "little", signed=True)
    assert lift(constant, 0x3000)["tail"] == 0x3000 + len(constant) + 123
    assert lift(constant, 0x4000)["tail"] == 0x4000 + len(constant) + 123
    countdown = COUNT_AND_SUM + b"\xe9" + (-123).to_bytes(4, "little", signed=True)
    assert lift(countdown, 0x3000)["tail"] == 0x3000 + len(countdown) - 123
    for mutation in [bytes([constant[0] ^ 1]) + constant[1:], constant[:-5] + b"\xe8" + constant[-4:]]:
        try:
            lift(mutation, 0x3000)
        except ValueError:
            continue
        raise AssertionError("changed instruction was falsely accepted")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("cold_runs", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    controls()
    args.out.mkdir()
    notes = []
    for source in sorted(args.cold_runs.glob("*/outcomes.tsv")):
        binary = source.parent.name
        target = args.source / binary
        elf = target.read_bytes()
        shard = args.out / binary
        shard.mkdir()
        with source.open(encoding="utf8", newline="") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                if row["status"] != "unresolved":
                    continue
                address, size = int(row["address"], 16), int(row["size"])
                machine = load_slice(elf, address, size)
                if row["bytes_sha256"] != hash_bytes(machine):
                    raise ValueError("cold-fragment providers disagree on the byte identity")
                try:
                    result = lift(machine, address)
                    load_slice(elf, result["tail"], 1)
                    raw = check_listing(target, address, machine, result)
                except ValueError as error:
                    notes.append({"binary": binary, "address": row["address"], "status": "unresolved",
                                  "bytes_sha256": hash_bytes(machine), "reason": str(error)})
                    continue
                body = (
                    "// Machine-state pseudocode. All input registers are live state at the cold entry.\n"
                    "// Memory operations use little-endian widths. State shown for normal execution.\n"
                    "// JUMP transfers the complete live state to the annotated hot continuation.\n"
                    f"// ELF symbol {row['name']} at {address:#x}, {size} bytes, SHA-256 {hash_bytes(machine)}\n\n"
                    "void cold_fragment(MachineState& s)\n{\n" + result["body"]
                    + f"\n    JUMP({result['tail']:#x}, s);\n}}\n"
                )
                file = f"{row['address']}.c"
                (shard / file).write_text(body, encoding="utf8")
                (shard / f"{row['address']}.objdump.txt").write_text(raw, encoding="utf8")
                notes.append({
                    "binary": binary, "elf_sha256": hash_bytes(elf), "address": row["address"],
                    "status": "pseudocode", "name": row["name"], "extent_bytes": size,
                    "bytes_sha256": hash_bytes(machine), "pseudocode_sha256": hash_bytes(body.encode()),
                    "file": f"{binary}/{file}", "scope": result["kind"], "tail": f"{result['tail']:#x}",
                    "loop_edge": result["loop_edge"], "instruction_count": result["instructions"],
                })
    (args.out / "summary.json").write_text(json.dumps(notes, indent=2) + "\n", encoding="utf8")
    print("Boundary-respecting outputs:", sum(row["status"] == "pseudocode" for row in notes), "/", len(notes))


if __name__ == "__main__":
    main()
