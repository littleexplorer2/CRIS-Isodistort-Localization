"""Read-only ELF inventory and SHA-bound REA pseudocode coverage audit.

Run with Linux Python (including WSL) and installed GNU nm/objdump. Only the
new --output directory is written. This is an evidence tool, not a scientific
calculation or a claim that decompiled code has been semantically understood.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[1]
PROGRAMS = ("iso", "findsym", "findsym_cifinput", "smodes", "comsubs")
OPERATIONS = {"procedure_pseudo_code", "analyze_function", "batch_decompile"}


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def canonical_address(value):
    if isinstance(value, str) and re.fullmatch(r"0x[0-9a-fA-F]+", value):
        return hex(int(value, 16))
    return None


def parse_nm(text):
    """Code-symbol candidates, retaining aliases without inflating entries."""
    return [{"address": hex(int(a, 16)), "type": kind, "name": name}
            for a, kind, name in re.findall(
                r"^([0-9a-fA-F]+)\s+([TtWwIi])\s+(.+)$", text, re.M)]


def parse_objdump_symbols(text):
    """GNU objdump -t has seven fixed flag columns; F/i mark functions."""
    result = []
    for line in text.splitlines():
        match = re.match(r"^([0-9a-fA-F]+) (.{7})\s+(\S+)\s+([0-9a-fA-F]+)\s+(.+)$", line)
        if not match:
            continue
        address, flags, section, size, name = match.groups()
        if ("F" in flags or "i" in flags) and section != "*UND*":
            result.append({"address": hex(int(address, 16)), "name": name,
                           "size": int(size, 16), "section": section,
                           "flags": flags})
    return result


def parse_objdump_heads(text):
    return [{"address": hex(int(a, 16)), "name": name}
            for a, name in re.findall(r"^([0-9a-fA-F]+) <([^>]+)>:$", text, re.M)]


def function_inventory(nm_text, symbols_text, assembly_text):
    nm, symbols, heads = (parse_nm(nm_text), parse_objdump_symbols(symbols_text),
                          parse_objdump_heads(assembly_text))
    entries = {}
    for source, values in (("nm_code_symbol", nm), ("elf_function_symbol", symbols),
                           ("objdump_disassembly_label", heads)):
        for item in values:
            entry = entries.setdefault(item["address"], {
                "address": item["address"], "names": [], "inventory_sources": [],
                "elf_function_sizes": [], "rea_pseudocode": [],
                "semantic_status": "not_assessed_by_this_audit"})
            if item["name"] not in entry["names"]:
                entry["names"].append(item["name"])
            if source not in entry["inventory_sources"]:
                entry["inventory_sources"].append(source)
            if "size" in item and item["size"] not in entry["elf_function_sizes"]:
                entry["elf_function_sizes"].append(item["size"])
    for entry in entries.values():
        entry["entry_kind"] = ("elf_function" if "elf_function_symbol" in entry["inventory_sources"]
                               else "unconfirmed_code_candidate_or_label")
    return sorted(entries.values(), key=lambda x: int(x["address"], 16)), {
        "nm_code_symbol_records": len(nm),
        "nm_unique_code_addresses": len({x["address"] for x in nm}),
        "elf_function_symbol_records": len(symbols),
        "elf_function_unique_addresses": len({x["address"] for x in symbols}),
        "objdump_disassembly_entry_labels": len(heads),
        "inventory_unique_addresses": len(entries),
    }


def unpack_evidence(document):
    """Yield actual Evidence, never derived manifests, snapshots or tool schemas."""
    if not isinstance(document, dict):
        return [], None
    response = document.get("response")
    if isinstance(response, dict):
        result = response.get("result", {})
        if response.get("error") or result.get("isError"):
            return [], "tool_error"
        evidence = result.get("structuredContent")
        if evidence is None:
            for block in result.get("content", []):
                if block.get("type") == "text":
                    try:
                        candidate = json.loads(block["text"])
                    except (ValueError, TypeError):
                        continue
                    if isinstance(candidate, dict) and candidate.get("evidence_id"):
                        evidence = candidate
                        break
        return ([evidence] if isinstance(evidence, dict) and evidence.get("evidence_id") else []), None
    if document.get("evidence_id") and document.get("operation"):
        return [document], None
    records = document.get("records")
    if isinstance(records, list):
        return [r for r in records if isinstance(r, dict) and r.get("evidence_id")], None
    return [], None


def pseudocode_items(evidence):
    operation = evidence.get("operation")
    normal = evidence.get("normalized_result")
    parameters = evidence.get("parameters") or {}
    if operation == "batch_decompile" and isinstance(normal, dict):
        for ordinal, item in enumerate(normal.get("items", [])):
            if isinstance(item, dict):
                yield dict(item, ordinal=ordinal)
    elif operation in OPERATIONS:
        selector = parameters.get("procedure")
        code = normal if isinstance(normal, str) else (
            normal.get("pseudocode") if isinstance(normal, dict) else None)
        procedure = normal.get("procedure") if isinstance(normal, dict) else None
        yield {"address": selector, "procedure": procedure, "pseudocode": code,
               "status": "ok", "ordinal": 0}


def attach_evidence(inventory, artifact_sha, evidence, source):
    """Count only nonempty successful pseudocode tied to this artifact digest."""
    accepted, rejected = [], []
    if evidence.get("operation") not in OPERATIONS:
        return accepted, rejected
    actual_sha = ((evidence.get("subject") or {}).get("digest") or {}).get("sha256")
    if actual_sha != artifact_sha:
        return accepted, [{**source, "evidence_id": evidence.get("evidence_id"),
                            "reason": "subject_sha256_mismatch_or_missing"}]
    by_address = {f["address"]: f for f in inventory}
    by_name = {}
    for entry in inventory:
        for name in entry["names"]:
            by_name.setdefault(name, set()).add(entry["address"])
    for item in pseudocode_items(evidence):
        selector = item.get("address")
        ref = {**source, "evidence_id": evidence.get("evidence_id"),
               "operation": evidence.get("operation"), "item_ordinal": item["ordinal"],
               "selector": selector, "provider": evidence.get("provider"),
               "analysis_profile_digest": (evidence.get("analysis_profile") or {}).get("digest"),
               "limitations": evidence.get("limitations", [])}
        reason = None
        code = item.get("pseudocode")
        procedure = item.get("procedure") or {}
        if item.get("status") != "ok" or item.get("error"):
            reason = "item_error"
        elif not isinstance(code, str) or not code.strip():
            reason = "empty_or_missing_pseudocode"
        elif procedure.get("status") == "unknown":
            reason = "procedure_identity_unknown"
        elif procedure.get("classification", {}).get("external"):
            reason = "external_function"
        address = canonical_address(procedure.get("address"))
        if not address and not reason:
            address = canonical_address(selector)
            if not address:
                matches = by_name.get(selector, set())
                if len(matches) == 1:
                    address = next(iter(matches))
                else:
                    reason = "unmatched_or_ambiguous_symbol"
        if not reason and address not in by_address:
            reason = "entry_outside_inventory"
        if reason:
            rejected.append({**ref, "reason": reason, "error": item.get("error")})
            continue
        ref.update(address=address, pseudocode_sha256=sha(code.encode("utf-8")),
                   pseudocode_bytes=len(code.encode("utf-8")))
        entry = by_address[address]
        key = (ref["evidence_id"], ref["item_ordinal"], ref["pseudocode_sha256"])
        if not any((r["evidence_id"], r["item_ordinal"], r["pseudocode_sha256"]) == key
                   for r in entry["rea_pseudocode"]):
            entry["rea_pseudocode"].append(ref)
        accepted.append(ref)
    return accepted, rejected


def evidence_files(roots, exclude):
    """Only selected evidence trees; never walk tool runtimes or vendor copies."""
    paths = set()
    for root in roots:
        for directory, folders, files in os.walk(root):
            folders[:] = [f for f in folders if f not in {"node_modules", "vendor", "isodata", ".git"}
                           and not (Path(directory) / f).resolve().is_relative_to(exclude)]
            for name in files:
                if name.endswith(".json") and not name.endswith("tools-list.json"):
                    path = Path(directory) / name
                    if not path.resolve().is_relative_to(exclude):
                        paths.add(path)
    return sorted(paths)


def capture(command, destination):
    result = subprocess.run(command, capture_output=True, check=False)
    destination.write_bytes(result.stdout)
    destination.with_suffix(destination.suffix + ".stderr").write_bytes(result.stderr)
    record = {"command": command, "returncode": result.returncode,
              "stdout_file": str(destination), "stdout_sha256": sha(result.stdout),
              "stderr_sha256": sha(result.stderr)}
    if result.returncode:
        raise RuntimeError(f"Static command failed: {record}")
    return result.stdout.decode("utf-8", errors="replace"), record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--evidence-root", action="append", type=Path,
                        help="Repeatable; defaults to evidence/native and evidence/phase2")
    args = parser.parse_args()
    output = args.output.resolve()
    if not output.is_relative_to(ROOT) or output.is_relative_to(ROOT / "vendor"):
        parser.error("output must be a new directory inside CRIS_REA, outside vendor")
    output.mkdir(parents=True, exist_ok=False)
    started = datetime.now(timezone.utc).isoformat()
    roots = args.evidence_root or [ROOT / "evidence/native", ROOT / "evidence/phase2"]
    if any(not p.resolve().is_relative_to(ROOT) for p in roots):
        parser.error("evidence roots must remain inside CRIS_REA")
    artifacts, commands = [], []
    for tool in ("nm", "objdump"):
        _, record = capture([tool, "--version"], output / f"{tool}-version.txt")
        commands.append(record)
    for name in PROGRAMS:
        binary = ROOT / "vendor/isobyu" / name
        raw = binary.read_bytes()
        if raw[:4] != b"\x7fELF":
            raise ValueError(f"Not ELF: {binary}")
        digest = sha(raw)
        texts = []
        for options, suffix in ((["nm", "-n", "--defined-only"], "nm.txt"),
                                (["objdump", "-t"], "symbols.txt"),
                                (["objdump", "-d"], "asm.txt")):
            text, record = capture([*options, str(binary)], output / f"{name}.{suffix}")
            commands.append(record)
            texts.append(text)
        inventory, counts = function_inventory(*texts)
        if sha(binary.read_bytes()) != digest:
            raise RuntimeError(f"Artifact changed during inventory: {binary}")
        if not counts["elf_function_unique_addresses"]:
            raise RuntimeError(f"No ELF function symbols parsed: {name}")
        artifacts.append({"name": name, "path": str(binary), "sha256": digest,
                          "size_bytes": len(raw), "inventory": inventory, "counts": counts})
    rejected, sources, parse_errors = [], [], []
    for path in evidence_files(roots, output):
        raw = path.read_bytes()
        try:
            document = json.loads(raw.decode("utf-8-sig"))
        except (UnicodeError, ValueError) as error:
            parse_errors.append({"path": str(path), "error": str(error), "sha256": sha(raw)})
            continue
        records, error = unpack_evidence(document)
        records = [e for e in records if e.get("operation") in OPERATIONS]
        if not records and not error:
            continue
        source = {"path": path.relative_to(ROOT).as_posix(), "sha256": sha(raw)}
        sources.append(source)
        if error:
            rejected.append({**source, "reason": error,
                             "request": document.get("request")})
        for evidence in records:
            digest = ((evidence.get("subject") or {}).get("digest") or {}).get("sha256")
            target = next((a for a in artifacts if a["sha256"] == digest), None)
            if target is None:
                rejected.append({**source, "evidence_id": evidence.get("evidence_id"),
                                 "reason": "subject_sha256_mismatch_or_missing"})
                continue
            _, failures = attach_evidence(target["inventory"], digest, evidence, source)
            rejected.extend(failures)
    summaries = []
    for artifact in artifacts:
        rows, counts = artifact["inventory"], artifact["counts"]
        counts["rea_pseudocode_unique_entries"] = sum(bool(r["rea_pseudocode"]) for r in rows)
        counts["missing_pseudocode_entries"] = len(rows) - counts["rea_pseudocode_unique_entries"]
        counts["elf_function_entries_with_pseudocode"] = sum(
            bool(r["rea_pseudocode"]) and "elf_function_symbol" in r["inventory_sources"] for r in rows)
        counts["elf_function_entries_missing_pseudocode"] = (
            counts["elf_function_unique_addresses"] - counts["elf_function_entries_with_pseudocode"])
        counts["non_function_inventory_candidates"] = len(rows) - counts["elf_function_unique_addresses"]
        for row in rows:
            row["pseudocode_status"] = "available" if row["rea_pseudocode"] else "missing"
        artifact["gaps"] = [r["address"] for r in rows if not r["rea_pseudocode"]]
        artifact["function_gaps"] = [r["address"] for r in rows
                                     if r["entry_kind"] == "elf_function" and not r["rea_pseudocode"]]
        artifact["sha256_after"] = sha(Path(artifact["path"]).read_bytes())
        if artifact["sha256_after"] != artifact["sha256"]:
            raise RuntimeError("Artifact changed during evidence audit")
        (output / f"{artifact['name']}.coverage.json").write_text(
            json.dumps(artifact, indent=2) + "\n", encoding="utf-8")
        summaries.append({k: artifact[k] for k in ("name", "sha256", "counts")})
    report = {
        "schema_version": 1, "started_at_utc": started,
        "finished_at_utc": datetime.now(timezone.utc).isoformat(),
        "scope": "Current ELF static inventory and retained SHA-bound REA pseudocode availability",
        "semantic_status": "not_assessed_by_this_audit",
        "limitations": [
            "Inventory is the union of GNU nm code-symbol addresses, ELF function-symbol addresses and objdump disassembly labels; aliases share one entry.",
            "Static inventory may miss stripped, computed or undiscovered code; it is not proof of all executable paths.",
            "Nonempty decompiler pseudocode is availability evidence, not proof of correct types, boundaries, control flow or scientific meaning.",
            "No target program was executed. Runtime behavior, indirect-call resolution and scientific semantics need separate evidence.",
            "Failed or empty responses, ambiguous identities and subject SHA mismatches are excluded. Duplicate retained Evidence does not inflate entry counts."],
        "artifacts": summaries, "commands": commands, "evidence_sources": sources,
        "rejected": rejected, "unreadable_json": parse_errors,
        "auditor_sha256": sha(Path(__file__).read_bytes()),
        "evidence_roots": [str(p.resolve()) for p in roots]}
    (output / "coverage-summary.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"output": str(output), "artifacts": summaries,
                      "rejected": len(rejected), "unreadable_json": len(parse_errors)}))


if __name__ == "__main__":
    main()
