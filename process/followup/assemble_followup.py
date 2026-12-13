"""Bind new recovery results to the 286 previous ELF addresses and build final output."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import re
import shutil
from zipfile import ZIP_DEFLATED, ZipFile

from recover_cold import hash_bytes, load_slice


ASSEMBLY = {"elf_disassembly", "entry_disassembly"}
STOCK = {"ghidra_pseudocode", "ghidra_retry_pseudocode"}


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def read_json(path):
    return json.loads(path.read_text(encoding="utf8"))


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf8")


def rows(path):
    with path.open(encoding="utf8", newline="") as file:
        return list(csv.DictReader(file, delimiter="\t"))


def absorb_fma4(root, emit):
    if root is None:
        return
    for note in read_json(root / "summary.json")["results"]:
        key = note["binary"], note["address"]
        if note["status"] == "recovered":
            require(note["gnu_lift_bytes_and_operand_order_agree"], f"{key}: FMA4 opcode comparison")
            emit(key, "kuna_fma4_pseudocode", root / note["path"], note["elf_function_bytes_sha256"],
                 note["elf_sha256"], note["artifact_sha256"], "Kuna with verified scalar FMA4 p-code")
        else:
            emit(key, None, None, None, None, None, note.get("reason", "Kuna FMA4 result unavailable"))


def absorb_mcount(root, emit):
    if root is None:
        return
    for note in read_json(root / "summary.json")["results"]:
        key = note["binary"], note["address"]
        if note["status"] == "recovered":
            emit(key, note["artifact_kind"], root / note["path"], note["elf_function_bytes_sha256"],
                 note["elf_sha256"], note["artifact_sha256"], "Verified conditional LOCK/shared instruction boundary")
        else:
            emit(key, None, None, None, None, None, note.get("reason", "No validated profile-counter pseudocode"))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="native WSL work directory used for the first pass")
    parser.add_argument("output", type=Path, help="new Windows transfer staging directory in WSL")
    parser.add_argument("--cold", required=True, type=Path)
    parser.add_argument("--cold-tails", required=True, type=Path)
    parser.add_argument("--source-report", required=True, type=Path)
    parser.add_argument("--alternates", required=True, type=Path)
    parser.add_argument("--mcount", type=Path)
    args = parser.parse_args()
    baseline = args.run / "stage"
    original = rows(baseline / "results/function-index.tsv")
    original_coverage = read_json(baseline / "results/coverage.json")
    gaps = {(r["binary"], r["address"]): r for r in original if r["artifact_kind"] in ASSEMBLY}
    require(len(gaps) == 286 and sum(".cold" in r["elf_names"] for r in gaps.values()) == 262,
            "initial 286-address inventory mismatch")
    programs = {name: (args.run / "input/isobyu" / name).read_bytes() for name in original_coverage}
    hashes = {name: hash_bytes(elf) for name, elf in programs.items()}
    require(all(hashes[b] == v["target_sha256"] for b, v in original_coverage.items()),
            "ELF hashes changed from independent first pass")
    stage = args.output
    stage.mkdir()
    results = stage / "results"
    results.mkdir()
    process = stage / "process/followup"
    process.mkdir(parents=True)

    accepted = {}
    diagnostic = defaultdict(list)

    def emit(key, kind, path, byte_hash, elf_hash, output_hash, detail):
        require(key in gaps, f"Unexpected candidate {key}")
        if kind is None:
            diagnostic[key].append(detail)
            return
        require(key not in accepted and kind.endswith("pseudocode"), f"Duplicate or invalid result {key}")
        binary, address = key
        data = path.read_bytes()
        expected = load_slice(programs[binary], int(address, 16), int(gaps[key]["elf_size"]))
        require(byte_hash == hash_bytes(expected) and elf_hash == hashes[binary], f"{key}: exact bytes/ELF mismatch")
        require(data.strip() and b"halt_baddata" not in data and b"Bad instruction" not in data,
                f"{key}: invalid decompiler artifact")
        require(output_hash is None or output_hash == hash_bytes(data), f"{key}: result SHA-256 mismatch")
        accepted[key] = kind, data, detail, byte_hash

    for path in sorted(args.cold.glob("*/outcomes.tsv")):
        binary = path.parent.name
        checkpoint_record = read_json(path.parent / "program.json")
        require(checkpoint_record["elf_sha256"] == hashes[binary], "incorrect private-program identity")
        for row in rows(path):
            key = binary, row["address"]
            if row["status"] == "pseudocode":
                require(not row["outside_pcode"] and int(row["size"]) == int(gaps[key]["elf_size"]),
                        f"{key}: exact-bound cold validation")
                emit(key, "ghidra_elf_cold_pseudocode", path.parent / row["file"], row["bytes_sha256"],
                     checkpoint_record["elf_sha256"], None, "Private exact-bound Ghidra cold partition")
            else:
                emit(key, None, None, None, None, None, row["detail"])
        dest = process / "cold" / binary
        dest.mkdir(parents=True)
        for name in ("outcomes.tsv", "headless.log", "candidates.tsv", "program.json"):
            shutil.copyfile(path.parent / name, dest / name)
    for note in read_json(args.cold_tails / "summary.json"):
        key = note["binary"], note["address"]
        if note["status"] == "pseudocode":
            emit(key, "exact_cold_tail_pseudocode", args.cold_tails / note["file"], note["bytes_sha256"],
                 note["elf_sha256"], note["pseudocode_sha256"], "Machine-state pseudocode with explicit hot continuation")
        else:
            emit(key, None, None, None, None, None, note["reason"])
    (process / "cold-tails").mkdir()
    shutil.copyfile(args.cold_tails / "summary.json", process / "cold-tails/summary.json")
    for listing in args.cold_tails.glob("*/*.objdump.txt"):
        target_dir = process / "cold-tails" / listing.parent.name
        target_dir.mkdir(exist_ok=True)
        shutil.copyfile(listing, target_dir / listing.name)

    fma = args.alternates / "fma4-recovery"
    absorb_fma4(fma, emit)
    absorb_mcount(args.mcount, emit)
    fma_dest = process / "fma4"
    fma_dest.mkdir()
    for name in ("build-fma4-spec.py", "recover-fma4.py"):
        shutil.copyfile(args.alternates / name, fma_dest / name)
    shutil.copyfile(fma / "summary.json", fma_dest / "summary.json")
    shutil.copyfile(args.alternates / "specs/build.json", fma_dest / "spec-build.json")
    shutil.copyfile(args.alternates / "specs/x86/data/languages/amd-fma4-overlay.sinc", fma_dest / "amd-fma4-overlay.sinc")
    fma_raw = fma_dest / "raw"
    fma_raw.mkdir()
    for item in (fma / "raw").glob("*.json.gz"):
        shutil.copyfile(item, fma_raw / item.name)

    state = defaultdict(Counter)
    followup = []
    first_count = 0
    with ZipFile(baseline / "results/native-code.zip") as first, \
            ZipFile(results / "native-code.zip", "x", ZIP_DEFLATED, compresslevel=6) as archive, \
            (results / "function-index.tsv").open("x", encoding="utf8", newline="") as table:
        writer = csv.DictWriter(table, fieldnames=list(original[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in original:
            binary, address = row["binary"], row["address"]
            key = binary, address
            if key in gaps:
                row["archive_member"] = ""
                row["sha256"] = ""
                choice = accepted.get(key)
                if choice:
                    kind, data, detail, machine_sha = choice
                    name = re.sub(r"[^A-Za-z0-9_.-]", "_", row["elf_names"].split("|")[0])[:88]
                    member = f"{binary}/{address}_{name}.c"
                    archive.writestr(member, data)
                    row.update(artifact_kind=kind, archive_member=member, sha256=hash_bytes(data), reason=detail)
                else:
                    detail = "; ".join(dict.fromkeys(diagnostic[key])) or row["reason"]
                    row.update(artifact_kind="unresolved", reason=detail)
                    machine_sha = hash_bytes(load_slice(programs[binary], int(address, 16), int(row["elf_size"])))
                followup.append({k: row[k] for k in ("binary", "address", "elf_names", "artifact_kind",
                                                     "archive_member", "sha256", "reason")} |
                                {"elf_bytes_sha256": machine_sha, "elf_sha256": hashes[binary]})
            elif row["archive_member"]:
                require(row["artifact_kind"] in STOCK, f"Unexpected input artifact {key}")
                data = first.read(row["archive_member"])
                require(row["sha256"] == hash_bytes(data), f"First-pass body mismatch {key}")
                archive.writestr(row["archive_member"], data)
                if row["elf_names"]:
                    first_count += 1
            if row["elf_names"]:
                state[binary][row["artifact_kind"]] += 1
            writer.writerow(row)

    require(first_count == 9229, "first-pass ELF body count mismatch")
    for binary, stats in state.items():
        summary = original_coverage[binary]
        require(summary["unique_defined_elf_functions"] == sum(stats.values()), f"{binary}: coverage denominator")
        summary["readable_elf_artifacts"] = {k: n for k, n in stats.items() if k != "unresolved"}
        summary["followup"] = {
            "initial_gap_count": sum(key[0] == binary for key in gaps),
            "recovered_by_method": {k: n for k, n in stats.items() if k not in STOCK and k != "unresolved"},
            "unresolved_addresses": [r["address"] for r in followup
                                     if r["binary"] == binary and r["artifact_kind"] == "unresolved"],
        }
    write_json(results / "coverage.json", original_coverage)
    write_json(process / "outcomes.json", followup)

    with ZipFile(results / "native-code.zip") as archive:
        final_index = rows(results / "function-index.tsv")
        members = [r for r in final_index if r["archive_member"]]
        require(archive.testzip() is None and len(members) == len(set(archive.namelist())),
                "Final archive integrity or inventory failure")
        require({r["archive_member"] for r in members} == set(archive.namelist()),
                "Final archive/index paths disagree")
        require(all(r["archive_member"].endswith(".c") and r["sha256"] == hash_bytes(archive.read(r["archive_member"]))
                    for r in members), "Unexpected assembly path or archive body SHA mismatch")
        require(all(not r["sha256"] and not r["archive_member"] for r in final_index
                    if r["artifact_kind"] == "unresolved"), "Unresolved body is not blank")
    for name in ("RecoverCold.java", "recover_cold.py", "lift_cold_tail.py", "assemble_followup.py"):
        shutil.copyfile(Path(__file__).resolve().parent / name, process / name)
    shutil.copytree(args.source_report, process / "source")
    counts = Counter(kind for kind, *_ in accepted.values())
    assert len(followup) == len(gaps) and len(accepted) == sum(counts.values())
    result = {"initial_gaps": len(gaps), "recovered": len(accepted), "unresolved": len(gaps)-len(accepted),
              "total_elf_pseudocode": first_count + len(accepted), "recovered_by_method": dict(counts)}
    write_json(process / "summary.json", result)
    print(json.dumps(result, ensure_ascii=False))


if __name__ == "__main__":
    main()
