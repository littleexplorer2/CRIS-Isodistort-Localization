"""Verify WSL REA exports against the ELF symbol tables and assemble indexed artifacts."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import shutil
import subprocess
from zipfile import ZIP_DEFLATED, ZipFile


TARGETS = ("iso", "findsym", "findsym_cifinput", "smodes", "comsubs")
SYMBOL = re.compile(
    r"^\s*\d+:\s+([0-9a-f]+)\s+(0x[0-9a-f]+|[0-9]+)\s+(FUNC|IFUNC)\s+\S+\s+\S+\s+(\d+)\s+(\S+)\s*$"
)
INSTRUCTION = re.compile(rb"^\s*([0-9a-f]+):\s+(?:[0-9a-f]{2} )+", re.MULTILINE)
INDEX_FIELDS = (
    "binary", "address", "elf_names", "elf_types", "elf_size", "ghidra_name",
    "ghidra_status", "artifact_kind", "archive_member", "sha256", "reason",
)


def require(condition, description):
    if not condition:
        raise ValueError(description)


def digest(data):
    return sha256(data).hexdigest()


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def read_symbols(data):
    symbols = defaultdict(list)
    for line in data.decode("utf-8").splitlines():
        match = SYMBOL.match(line)
        if match:
            start, size, kind, _, name = match.groups()
            address = int(start, 16)
            if address:
                size_value = int(size, 16 if size.startswith("0x") else 10)
                symbols[address].append((name, kind, size_value))
    return symbols


def elf_disassembly(target, address, size):
    end = address + max(1, size)
    listing = subprocess.check_output([
        "objdump", "-d", "--wide", f"--start-address={address:#x}", f"--stop-address={end:#x}", str(target),
    ])
    first = INSTRUCTION.search(listing)
    require(first and int(first.group(1), 16) == address, f"{target.name} {address:#x}: no entry instruction")
    return listing.replace(str(target).encode(), target.name.encode(), 1)


def verified_alternate(work, binary, address, target_hash):
    source = work / "alternate" / f"{binary}-{address:#x}-ghidra256.bundle.json"
    if not source.is_file():
        return None
    bundle = read_json(source)
    matching = [
        evidence for evidence in bundle["records"]
        if evidence["operation"] == "procedure_pseudo_code"
        and evidence["subject"]["identity"]["sha256"] == target_hash
        and evidence["provider"]["id"] == "ghidra"
        and evidence["parameters"]["procedure"] == f"{address:#x}"
        and isinstance(evidence["normalized_result"], str)
        and evidence["normalized_result"].strip()
    ]
    require(len(matching) == 1, f"{binary} {address:#x}: ambiguous or missing fresh retry evidence")
    evidence, = matching
    body = f"// REA Ghidra 256 MiB targeted retry\n// address: {address:#x}\n"
    body += f'// evidence: {evidence["evidence_id"]}\n'
    body += evidence["normalized_result"]
    return body.encode("utf-8"), evidence["evidence_id"]


def assemble_one(binary, source, work, process, archive, index_writer):
    target = source / binary
    target_bytes = target.read_bytes()
    target_hash = digest(target_bytes)
    require(target_bytes[:6] == b"\x7fELF\x02\x01", f"{binary}: unexpected ELF format")
    data = work / "decompiled" / binary
    evidence_path = work / f"{binary}.export.json"
    evidence = read_json(evidence_path)
    summary = evidence["normalized_result"]
    provider_index = read_json(data / "decompile-index.json")
    journal_bytes = (data / "decompile-journal.jsonl").read_bytes()
    header, *journal = [json.loads(line) for line in journal_bytes.splitlines()]
    require(
        target_hash == evidence["subject"]["identity"]["sha256"] == summary["target_sha256"]
        == provider_index["target_sha256"] == header["target_sha256"],
        f"{binary}: target digest mismatch",
    )
    require(
        summary["analysis_profile_digest"] == provider_index["analysis_profile_digest"]
        == header["analysis_profile_digest"] and summary["provider"]["id"] == "ghidra"
        and header["provider"] == provider_index["provider"] == summary["provider"],
        f"{binary}: provider/profile mismatch",
    )
    ghidra = {int(row["address"], 16): row for row in provider_index["functions"]}
    require(all(row["kind"] == "function" for row in journal), f"{binary}: invalid journal row")
    old_journal = {
        int(row["address"], 16): {key: value for key, value in row.items() if key != "kind"}
        for row in journal
    }
    require(
        len(ghidra) == summary["counts"]["selected"] == len(journal) == len(old_journal)
        and ghidra == old_journal and not summary["counts"]["remaining"],
        f"{binary}: inconsistent index and journal",
    )
    counts = Counter(row["status"] for row in ghidra.values())
    require(
        set(counts) <= {"written", "failed", "external"} and
        all(counts[key] == summary["counts"][key] for key in ("written", "failed", "external")),
        f"{binary}: inconsistent result counts",
    )

    elf_symbol_bytes = (work / f"{binary}.readelf-symbols.txt").read_bytes()
    symbols = read_symbols(elf_symbol_bytes)
    require(symbols, f"{binary}: missing FUNC/IFUNC entries")
    provided = Counter()
    checked_code = set()
    for address in sorted(set(symbols) | set(ghidra)):
        matches = symbols.get(address, [])
        details = ghidra.get(address, {})
        status = details.get("status", "not_in_ghidra_inventory")
        name = details.get("name") or matches[0][0]
        size = max((row[2] for row in matches), default=0)
        reason = details.get("failure", {}).get("message", "")
        archive_member = ""
        artifact_hash = ""
        kind = "none"
        artifact = None
        if status == "written":
            relative = f"functions/{address:#x}.c"
            require(details["relative_path"] == relative, f"{binary} {address:#x}: unsafe export path")
            selected = data / relative
            artifact = selected.read_bytes()
            require(
                artifact.strip() and digest(artifact) == details["sha256"]
                and f"// address: {address:#x}".encode() in artifact.splitlines()[:6],
                f"{binary} {address:#x}: wrong decompiled text or digest",
            )
            checked_code.add(relative)
            kind = "ghidra_pseudocode"
        else:
            alternate = verified_alternate(work, binary, address, target_hash)
            if alternate:
                artifact, evidence_id = alternate
                kind = "ghidra_retry_pseudocode"
                reason = f"256 MiB retry {evidence_id}; initial attempt: {reason}"
            elif matches:
                artifact = elf_disassembly(target, address, size)
                kind = "elf_disassembly" if size else "entry_disassembly"
                if not reason:
                    reason = "ELF symbol entry absent from the stock Ghidra function inventory"
        if artifact is not None:
            safe_name = re.sub(r"[^A-Za-z0-9._-]", "_", name)[:88]
            suffix = ".c" if kind.endswith("pseudocode") else ".asm"
            archive_member = f"{binary}/{address:#x}_{safe_name}{suffix}"
            archive.writestr(archive_member, artifact)
            artifact_hash = digest(artifact)
        if matches:
            provided[kind] += 1
        index_writer.writerow(dict(zip(INDEX_FIELDS, [
            binary, f"{address:#x}", "|".join(sorted({item[0] for item in matches})),
            "|".join(sorted({item[1] for item in matches})), size if matches else "",
            details.get("name", ""), status, kind, archive_member, artifact_hash, reason,
        ])))
    actual_files = {p.relative_to(data).as_posix() for p in (data / "functions").glob("*.c")}
    require(checked_code == actual_files, f"{binary}: unexpected or unindexed pseudocode")
    require(not provided["none"], f"{binary}: an ELF function has no readable code")
    target_process = process / binary
    target_process.mkdir(exist_ok=True)
    shutil.copyfile(evidence_path, target_process / "rea-export.json")
    with (target_process / "rea-journal.jsonl.gz").open("wb") as output:
        output.write(gzip.compress(journal_bytes, compresslevel=6, mtime=0))
    (target_process / "elf-symbols.txt.gz").write_bytes(gzip.compress(elf_symbol_bytes, mtime=0))
    for file, alternate in [
        (work / "logs" / f"{binary}.elf.txt", "elf.txt"),
        (work / "logs" / f"{binary}.rea-decompile.stderr", "rea-decompile.stderr"),
    ]:
        if file.exists() and not (target_process / alternate).exists():
            shutil.copyfile(file, target_process / alternate)
    return {
        "target_sha256": target_hash,
        "build_id": next((line.split(":")[-1].strip() for line in
                          (target_process / "elf.txt").read_text().splitlines()
                          if "Build ID:" in line), None),
        "bytes": len(target_bytes),
        "rea_evidence_id": evidence["evidence_id"],
        "analysis_profile_digest": header["analysis_profile_digest"],
        "ghidra": {**summary["counts"], "listed_but_not_defined_elf_functions": len(set(ghidra) - set(symbols))},
        "unique_defined_elf_functions": len(symbols),
        "readable_elf_artifacts": dict(provided),
        "failed_ghidra_functions": [
            {"name": row["name"], "address": row["address"], **row["failure"]}
            for row in ghidra.values() if row["status"] == "failed"
        ],
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("stage", type=Path)
    parser.add_argument("--targets", nargs="+", choices=TARGETS, default=TARGETS)
    args = parser.parse_args()
    results = args.stage / "results"
    process = args.stage / "process/static"
    results.mkdir(parents=True, exist_ok=True)
    process.mkdir(parents=True, exist_ok=True)
    with ZipFile(results / "native-code.zip", "x", ZIP_DEFLATED, compresslevel=6) as archive, \
            (results / "function-index.tsv").open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, INDEX_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        report = {name: assemble_one(name, args.source, args.work, process, archive, writer) for name in args.targets}
    with ZipFile(results / "native-code.zip") as archive:
        require(archive.testzip() is None, "generated archive failed CRC validation")
        with (results / "function-index.tsv").open(encoding="utf-8", newline="") as stream:
            packaged = [entry for entry in csv.DictReader(stream, delimiter="\t") if entry["archive_member"]]
        require(set(archive.namelist()) == {entry["archive_member"] for entry in packaged}, "archive index mismatch")
        require(all(digest(archive.read(entry["archive_member"])) == entry["sha256"] for entry in packaged),
                "packaged artifact hash mismatch")
    (results / "coverage.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    for name, data in report.items():
        print(name, data["unique_defined_elf_functions"], data["ghidra"]["written"], data["readable_elf_artifacts"])


if __name__ == "__main__":
    main()
