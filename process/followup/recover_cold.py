"""Disassemble at the ELF symbol bounds and decompile the actual cold fragment."""

from argparse import ArgumentParser
from collections import Counter
import csv
import hashlib
import json
import os
from pathlib import Path
import struct
import subprocess


def hash_bytes(data):
    return hashlib.sha256(data).hexdigest()


def load_slice(elf, address, length):
    if elf[:6] != b"\x7fELF\x02\x01" or struct.unpack_from("<H", elf, 18)[0] != 62:
        raise ValueError("expected little-endian ELF64 x86-64")
    phoff = struct.unpack_from("<Q", elf, 32)[0]
    phentsize, phnum = struct.unpack_from("<HH", elf, 54)
    spans = [struct.unpack_from("<IIQQQQQQ", elf, phoff + i * phentsize) for i in range(phnum)]
    mapped = [
        elf[offset + address - start : offset + address - start + length]
        for kind, flags, offset, start, _, size, _, _ in spans
        if kind == 1 and flags & 1 and start <= address and address + length <= start + size
    ]
    if len(mapped) != 1 or len(mapped[0]) != length:
        raise ValueError("Symbol is not within one file-backed executable PT_LOAD range")
    return mapped[0]


def choose_checkpoint(directory, elf_hash):
    candidates = []
    for marker in directory.glob("*/current.json"):
        receipt = json.loads(marker.read_text())
        if receipt["target_sha256"] == elf_hash:
            source = receipt["source"]
            filename = marker.parent / source["file"]
            if hash_bytes(filename.read_bytes()) != source["sha256"]:
                raise ValueError("Ghidra checkpoint digest mismatch")
            candidates.append(filename)
    if len(candidates) != 1:
        raise ValueError(f"expected exactly one checkpoint for {elf_hash}")
    return candidates[0]


def recover(args, binary, rows):
    source = args.run / "input/isobyu" / binary
    elf = source.read_bytes()
    elf_hash = hash_bytes(elf)
    checkpoint = choose_checkpoint(args.run / "work/ghidra-checkpoints", elf_hash)
    target = args.output / binary
    target.mkdir()
    transient = target / "scratch-project"
    transient.mkdir()
    spec = target / "candidates.tsv"
    with spec.open("x", encoding="utf8", newline="") as file:
        writer = csv.writer(file, delimiter="\t", lineterminator="\n")
        for row in rows:
            start, size = int(row["address"], 16), int(row["elf_size"])
            name, *_ = row["elf_names"].split("|")
            writer.writerow((row["address"], size, name, hash_bytes(load_slice(elf, start, size))))
    here = Path(__file__).resolve().parent
    argv = [
        str(args.headless), str(transient), f"cold_{binary}", "-import", str(checkpoint),
        "-noanalysis", "-scriptPath", str(here), "-postScript", "RecoverCold.java", str(spec),
        str(target), elf_hash, "-deleteProject",
    ]
    env = os.environ.copy()
    with (target / "headless.log").open("xb") as log:
        outcome = subprocess.run(argv, stdout=log, stderr=subprocess.STDOUT, env=env, timeout=420)
    with (target / "program.json").open("x", encoding="utf8") as record:
        json.dump({"binary": binary, "elf_sha256": elf_hash, "checkpoint": str(checkpoint),
                   "checkpoint_sha256": hash_bytes(checkpoint.read_bytes()), "argv": argv,
                   "returncode": outcome.returncode}, record, indent=2)
        record.write("\n")
    if outcome.returncode != 0:
        raise RuntimeError(f"{binary}: headless status {outcome.returncode}")
    with (target / "outcomes.tsv").open(encoding="utf8", newline="") as file:
        notes = list(csv.DictReader(file, delimiter="\t"))
    if [row["address"] for row in notes] != [row["address"] for row in rows]:
        raise RuntimeError(f"{binary}: missing or out-of-order results")
    shard = {row["address"]: row for row in notes}
    for row in rows:
        note = shard[row["address"]]
        if note["status"] == "pseudocode":
            start, size = int(row["address"], 16), int(row["elf_size"])
            correct = note["bytes_sha256"] == hash_bytes(load_slice(elf, start, size))
            file = target / note["file"]
            if not correct or note["outside_pcode"] or not file.read_bytes().strip():
                raise RuntimeError(f"{binary} {row['address']}: doubtful exact result")
    print(binary, Counter(row["status"] for row in notes), flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("headless", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--target", action="append")
    args = parser.parse_args()
    args.output.mkdir()
    with (args.run / "stage/results/function-index.tsv").open(encoding="utf8", newline="") as handle:
        gaps = [
            row for row in csv.DictReader(handle, delimiter="\t")
            if row["ghidra_status"] == "not_in_ghidra_inventory"
            and row["artifact_kind"] == "elf_disassembly"
        ]
    if len(gaps) != 262 or any(".cold" not in row["elf_names"] for row in gaps):
        raise ValueError("unexpected cold partition inventory")
    for name in dict.fromkeys(row["binary"] for row in gaps):
        if args.target is None or name in args.target:
            recover(args, name, [row for row in gaps if row["binary"] == name])


if __name__ == "__main__":
    main()
