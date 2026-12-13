"""Inspect the official Linux package for source payloads and file references."""
from collections import Counter
from hashlib import file_digest, sha256
import json
from pathlib import Path
import re
import subprocess
import sys
from zipfile import ZipFile


TARGETS = ("iso", "findsym", "findsym_cifinput", "smodes", "comsubs")
FORTRAN = re.compile(r"\.(?:f|for|ftn|f66|f77|f90|f95|f03|f08|f18|fpp)$", re.I)
SECTION = re.compile(r"^\s*\[\s*[1-9]\d*\]\s+(\S+)\s+\S+\s+[0-9a-f]+\s+([0-9a-f]+)\s+([0-9a-f]+)\s", re.M)
SOURCE_MARKER = re.compile(r"^\.(?:debug|zdebug|gnu_debug|stab|gdb|gnu\.lto|llvm|source|src)(?:[_.].*|[^.]*)$")
DEBUG_COMPANION = re.compile(r"\.(?:debug|dbg|dwo|dwp|pdb|dsym)$", re.I)


def run(*args):
    return subprocess.check_output(args, text=True, encoding="utf-8", errors="replace")


def inspect_target(path, archive):
    name = path.name
    with path.open("rb") as file:
        digest = file_digest(file, "sha256").hexdigest()
    assert digest == sha256(archive.read(name)).hexdigest(), name
    sections_cmd = ["readelf", "--section-headers", "--wide", str(path)]
    sections = {
        section: (int(offset, 16), int(length, 16))
        for section, offset, length in SECTION.findall(run(*sections_cmd))
    }
    debug_cmd = ["readelf", "--debug-dump=info", "--debug-dump=rawline", "--debug-dump=links",
                 "--debug-dump=no-follow-links", str(path)]
    debug_output = run(*debug_cmd)
    symbol_cmd = ["readelf", "--syms", "--wide", str(path)]
    symbol_rows = [line.split() for line in run(*symbol_cmd).splitlines()]
    source_symbols = [row[7] for row in symbol_rows if len(row) >= 8 and row[3] == "FILE" and FORTRAN.search(row[7])]
    rodata_offset, rodata_size = sections[".rodata"]
    strings_cmd = ["strings", "-a", "-t", "x", str(path)]
    source_strings = []
    for line in run(*strings_cmd).splitlines():
        fields = line.strip().split(maxsplit=1)
        if len(fields) != 2:
            continue
        offset, text = fields
        if rodata_offset <= int(offset, 16) < rodata_offset + rodata_size and FORTRAN.search(text):
            source_strings.append({"file_offset": offset, "text": text})
    ids = re.findall(r"Build ID:\s+([a-f0-9]+)", run("readelf", "--notes", str(path)))
    assert len(ids) == 1, name
    dwarf = json.loads(run("rea", "inspect-dwarf-units", str(path), "--json"))
    links = json.loads(run("rea", "inspect-elf-debug-link", str(path), "--json"))
    for observation in (dwarf, links):
        assert observation["subject"]["identity"]["sha256"] == digest, name
    link_result = links["normalized_result"]
    assert ids[0] == link_result["build_id"]["hex"], name
    candidate = Path("/usr/lib/debug/.build-id") / ids[0][:2] / (ids[0][2:] + ".debug")
    return {
        "sha256": digest,
        "build_id": ids[0],
        "sections": list(sections),
        "readelf_source_metadata_sections": [section for section in sections if SOURCE_MARKER.match(section)],
        "readelf_debug_dump": debug_output,
        "fortran_file_symbol_count": len(source_symbols),
        "fortran_file_symbol_examples": list(dict.fromkeys(source_symbols))[:12],
        "rodata_source_looking_strings_count": len(source_strings),
        "rodata_source_looking_strings_examples": [
            row for row in source_strings if "../source/" in row["text"]
        ][:12],
        "usr_lib_debug_candidate": str(candidate),
        "usr_lib_debug_candidate_exists": candidate.is_file(),
        "commands": [sections_cmd, debug_cmd, symbol_cmd, strings_cmd],
        "rea_dwarf": dwarf,
        "rea_debug_link": links,
    }


def main():
    archive_path = Path(sys.argv[1]).resolve(strict=True)
    target_root = Path(sys.argv[2]).resolve(strict=True)
    output = Path(sys.argv[3]).resolve()
    with ZipFile(archive_path) as archive:
        assert archive.testzip() is None, "ZIP CRC mismatch"
        members = archive.namelist()
        assert all(count == 1 for count in Counter(members).values()), "duplicate ZIP members"
        payload = {
            "archive_path": str(archive_path),
            "archive_sha256": sha256(archive_path.read_bytes()).hexdigest(),
            "archive_members": members,
            "archive_fortran_source_members": [name for name in members if FORTRAN.search(name)],
            "archive_debug_companion_members": [name for name in members if DEBUG_COMPANION.search(name)],
            "targets": {target: inspect_target(target_root / target, archive) for target in TARGETS},
        }
    with output.open("x", encoding="utf-8") as stream:
        json.dump(payload, stream, indent=2)
        stream.write("\n")


if __name__ == "__main__":
    main()
