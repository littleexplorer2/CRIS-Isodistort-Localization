"""Run the registered Method 2 collection from durable IAB observations."""

from __future__ import annotations

import argparse
import os
import json
from math import isfinite
from os import scandir
from pathlib import Path
import re
from stat import S_ISREG
import time
from collections import defaultdict
from hashlib import sha256

from capture import (
    ARCHIVE, RESULT_FILES, ROOT, STAGING, Page, batch_lock, browser_action_time,
    browser_download_is_new, candidate_path, capture_run, check_method2_k_context, check_transfer_receipt,
    check_direct_form, check_direct_transfer, check_export_header,
    cif_input, digest, download_identity, download_inbox, local_file, method2_parameters, name_component, now,
    official_url, read_object, receive, start, archive,
)
from edge_batch import DOWNLOADS
from download_cleanup import cleanup_downloads
from iab_evidence import (
    IrOptions, browser_document, accepted_fields, atomic_json, disk_index, freeze_listing, observation, recheck_details,
    stage_details, write_once,
)


RETRY_SECONDS = (45, 90, 300, 900)
DOWNLOAD_GRACE = 45
DOWNLOAD_STABLE = 1.0
RETRYABLE = {"blank", "temporary_http", "network", "tab_lost", "incomplete", "download_missing"}
EXPLICIT_BLOCK = {"forbidden", "challenge", "permission", "download_unresolved"}
PLAN_KEYS = ("k_folder", "k_point", "parameters", "nmod")


def session_directory(root: Path, session: str) -> Path:
    folder = root / ".capture_runs" / name_component(session)
    if folder.resolve(strict=True) != folder or not folder.is_dir():
        raise ValueError("Use a registered session in this collection workspace")
    return folder


def plan_points(scope: dict, root: Path) -> list[dict]:
    if (scope.get("track") != "official" or scope.get("method2_irrep_count") != 1
            or set(scope.get("distortion_types", ())) != {"strain", "displacive_all_sites"}):
        raise ValueError("This browser campaign requires the approved single-IR strain and displacement scope")
    points = []
    for material in scope["collection_order"]:
        parent = cif_input(root / material["parent"], root)
        if parent["sha256"] != material["sha256"]:
            raise ValueError("The original parent CIF no longer matches the registered scope")
        for entry in material["method2"]:
            query = {name: entry[name] for name in PLAN_KEYS}
            method2_parameters({**query, "ir": "registered"})
            if query["nmod"] != 0:
                raise ValueError("This campaign accepts the existing four-file 3D export contract")
            points.append({"key": f"p{len(points) + 1:03d}", "parent": parent, "query": query,
                           "label": entry["label"], "scope_entry": entry})
    return points


def check_hashes(directory: Path, hashes: dict) -> None:
    if not set(RESULT_FILES.values()) <= hashes.keys():
        raise ValueError("The official archive is missing a required export")
    actual = {path.relative_to(directory).as_posix() for path in directory.rglob("*") if path.is_file()}
    if actual != set(hashes):
        raise ValueError("The official archive file set changed")
    for path, expected in hashes.items():
        if digest(local_file(directory, path)) != expected:
            raise ValueError("An existing official archive file changed")


def check_receipt(run: Path, number: int, row: str, destination: Path, root: Path, verified: Path | None = None) -> dict:
    if verified is None:
        verified = local_file(run, f"receipt-c{number:03d}.json.verified.json")
    record = read_object(verified)
    receipt_path = Path(record["receipt"])
    page_path = Path(record["result_page"]["path"])
    if (Path(record["run"]) != run or receipt_path.parent.resolve() != receipt_path.parent
            or not receipt_path.is_relative_to(run) or not page_path.is_relative_to(run)
            or Path(record["destination"]) != destination or destination.resolve() != destination
            or record["candidate_row"] != row or record["run_json_sha256"] != digest(run / "run.json")
            or record["receipt_json_sha256"] != digest(local_file(run, receipt_path.relative_to(run).as_posix()))
            or record["result_page"]["sha256"] != digest(local_file(run, page_path.relative_to(run).as_posix()))):
        raise ValueError("Existing publication does not match the exact frozen candidate")
    origin = read_object(receipt_path)
    if not official_url(origin["source_url"]) or origin["candidate_row"] != row:
        raise ValueError("Existing publication lacks its official candidate identity")
    if "iab_details" in origin:
        recheck_details(run, origin["iab_details"])
    if "iab_listing" in origin:
        listing = origin["iab_listing"]
        checked_reference(run, listing["context"], listing["sha256"])
    legacy = origin.get("iab_evidence")
    if legacy and "details" in legacy:
        details = checked_reference(run, legacy["details"], legacy["details_sha256"])
        index = checked_reference(run, legacy["candidate_index"], legacy["candidate_index_sha256"])
        if index.name != "候选索引.json":
            raise ValueError("The IAB receipt does not reference its frozen roster")
        source = read_object(details)
        proof = checked_reference(run, source["source"], source["source_sha256"])
        originals = read_object(proof)["details"]
        dom_key = "dom" if "dom" in originals else "live_dom"
        for name in (dom_key, "mhtml"):
            artifact = originals[name]
            saved = Path(artifact["path"])
            if not saved.is_relative_to(run) or digest(local_file(run, saved.relative_to(run).as_posix())) != artifact["sha256"]:
                raise ValueError("Original IAB details evidence changed")
    for path, expected in record.get("transfer_receipts_sha256", {}).items():
        note = local_file(run, path)
        if digest(note) != expected:
            raise ValueError("An original browser transfer receipt changed")
        if origin.get("direct_exports") and path in origin["direct_exports"]:
            transfer = read_object(note)
            role = transfer["role"]
            target = local_file(run, origin["files"][role])
            if (transfer["row"] != row or transfer["transfer"] != "browser_form_http"
                    or check_transfer_receipt(run, target, digest(target), "official") != note):
                raise ValueError("The archived direct export is no longer verifiable")
    if not destination.is_relative_to(root / ARCHIVE):
        raise ValueError("Existing publication is outside the official archive")
    check_hashes(destination, record["sha256"])
    return record


def checked_reference(folder: Path, path: str, fingerprint: str) -> Path:
    result = local_file(folder, path)
    if digest(result) != fingerprint:
        raise ValueError("The registered historical completion evidence changed")
    return result


class PriorOfficial:
    """Index prior frozen receipts once for the official points accepted on startup."""

    def __init__(self, root: Path):
        self.root = root
        self.files = defaultdict(list)
        self.promoted = {}
        self.pages = {}
        staging = root / ".capture_runs"
        for verified in staging.rglob("*.verified.json"):
            data = read_object(verified)
            if isinstance(data.get("destination"), str):
                destination = Path(data["destination"])
                if destination.is_relative_to(root / ARCHIVE):
                    self.files[destination].append(verified)
        for manifest in staging.glob("*/移交清单.json"):
            for candidate in read_object(manifest).get("candidates", ()):
                path = root / ARCHIVE / candidate["destination"]
                if path.is_relative_to(root / ARCHIVE):
                    self.promoted[path] = candidate

    def verify(self, point: dict, destination: Path):
        root = self.root
        for verified in self.files.get(destination, ()):
            data = read_object(verified)
            run, job = capture_run(Path(data["run"]), root)
            if (job["parent"]["sha256"] != point["parent"]["sha256"] or job["method"] != 2
                    or any(job["query"].get(key) != point["query"][key] for key in PLAN_KEYS)):
                continue
            path = Path(data["result_page"]["path"])
            if not path.is_relative_to(run):
                raise ValueError("The prior official list escapes its capture run")
            if path not in self.pages:
                self.pages[path] = Page(local_file(run, path.relative_to(run).as_posix()))
            page = self.pages[path]
            target, _ = candidate_path(job, page, data["candidate_row"])
            actual = root / ARCHIVE / point["parent"]["name"] / "官网" / target
            if actual != destination:
                raise ValueError("The prior official receipt has a conflicting result path")
            check_receipt(run, 0, data["candidate_row"], destination, root, verified)
            return
        promotion = self.promoted.get(destination)
        if not promotion or any(promotion["query"].get(key) != point["query"][key] for key in PLAN_KEYS):
            raise ValueError(f"No verified evidence for prior official candidate {destination.name}")
        check_hashes(destination, promotion["sha256"])


def imported_count(root: Path, point: dict, expected: int | None, previous: PriorOfficial) -> int:
    directory = root / ARCHIVE / point["parent"]["name"] / "官网" / "Method2" / point["query"]["k_folder"] / "nmod0"
    if directory.resolve() != directory or not directory.is_dir():
        raise ValueError("A previously accepted point lacks its official result directory")
    groups = [item for item in directory.iterdir() if item.is_dir() and not item.name.startswith(".")]
    if not groups or (expected is not None and len(groups) != expected):
        raise ValueError(f"Prior accepted count differs for {point['label']}")
    for group in groups:
        if group.resolve() != group:
            raise ValueError("An already accepted official result group is indirect")
        previous.verify(point, group)
    return len(groups)


def import_point(folder: Path, root: Path, point: dict, legacy: dict, previous: PriorOfficial | None) -> dict | None:
    name, label = point["parent"]["name"], point["label"]
    method = legacy.get("materials", {}).get(name, {}).get("method2", {})
    complete = method.get("complete_points", {}).get(label)
    if complete:
        proof = checked_reference(folder, complete["status"], complete["sha256"])
        status = read_object(proof)["method2"][label]
        if status["state"] != "complete" or any(status["query"][key] != point["query"][key] for key in PLAN_KEYS):
            raise ValueError("Prior point completion differs from the registered query")
        return {"historical": True, "proof": proof.relative_to(folder).as_posix(),
                "proof_sha256": complete["sha256"],
                "count": imported_count(root, point, complete["candidate_count"], previous)}
    if label in method.get("previously_complete_k_points", ()) and point["scope_entry"].get("state") == "previously_complete":
        return {"historical": True, "proof": "采集范围.json", "count": imported_count(root, point, None, previous)}
    if method.get("state") == "complete" and label in method.get("candidates_by_k", {}):
        proof = legacy.get("completed_k_evidence", {}).get(label)
        result = {"historical": True, "count": imported_count(root, point, method["candidates_by_k"][label], previous)}
        if proof and "ir_list" in proof:
            source = proof["ir_list"]
            checked_reference(folder, source["path"], source["sha256"])
            result["proof"] = source["path"]
            result["proof_sha256"] = source["sha256"]
        return result
    return None


def import_ir(folder: Path, root: Path, point: dict, ir: str, legacy: dict,
              receipts: list[tuple[Path, dict]] | None = None) -> str | None:
    method = legacy.get("materials", {}).get(point["parent"]["name"], {}).get("method2", {})
    partial = method.get("partial_points", {}).get(point["label"], {})
    if ir not in partial.get("complete_irs", ()):
        return None
    item = partial.get("closed_ir_receipts", {}).get(ir, partial)
    proof = checked_reference(folder, item["receipt"], item["sha256"])
    saved = read_object(proof)
    if (saved["state"] != "complete" or saved["mother_sha256"] != point["parent"]["sha256"]
            or saved["query"] != {**point["query"], "ir": ir} or not saved["candidates"]):
        raise ValueError("An earlier IR closure belongs to a different query")
    rows = [item["row"] for item in saved["candidates"]]
    original_pages = {}
    for number, candidate in enumerate(saved["candidates"], 1):
        reference = Path(candidate["receipt"])
        if not reference.is_relative_to(STAGING):
            raise ValueError("Prior IR receipt must belong to the official capture staging tree")
        verified = checked_reference(root / STAGING, reference.relative_to(STAGING).as_posix(),
                                     candidate["receipt_sha256"])
        row = candidate["row"]
        record = read_object(verified)
        run, job = capture_run(Path(record["run"]), root)
        listing = Path(record["result_page"]["path"])
        if listing not in original_pages:
            original_pages[listing] = Page(listing)
        page = original_pages[listing]
        relative, _ = candidate_path(job, page, row)
        destination = root / ARCHIVE / point["parent"]["name"] / "官网" / relative
        if (page.rows != rows or number != candidate["row_number"] or job["parent"]["sha256"] != point["parent"]["sha256"]
                or job["query"] != saved["query"] or (root / candidate["directory"]) != destination):
            raise ValueError("Prior IR closure does not identify the archived official row")
        checked = check_receipt(run, number, row, destination, root, verified)
        if receipts is not None:
            receipts.append((run, checked))
    return proof.relative_to(folder).as_posix()


class Campaign:
    def __init__(self, root: Path, folder: Path, inbox: Path | None, *, legacy: Path | None = None,
                 clock=time.time, cleanup_enabled=True, require_browser_scope=False,
                 defer_cleanup=False, cleanup_only=False, progress=None):
        self.root = root
        self.folder = folder
        self.inbox = download_inbox(inbox, root)
        self.site = None
        self.clock = clock
        self.require_browser_scope = require_browser_scope
        self.control = folder / "iab-campaign"
        self.control.mkdir(exist_ok=True)
        if self.control.resolve() != self.control:
            raise ValueError("The running campaign directory is indirect")
        if cleanup_only and defer_cleanup:
            raise ValueError("Deferred collection and cleanup-only cannot be combined")
        scope = local_file(folder, "采集范围.json")
        self.points = plan_points(read_object(scope), root)
        # A restarted worker must not retire files before the independent end-of-run review.
        hold = self.control / "defer-download-cleanup.json"
        policy = {"scope_sha256": digest(scope), "cleanup": "explicit_after_review"}
        if defer_cleanup:
            atomic_json(hold, policy, immutable=True)
        try:
            hold.lstat()
        except FileNotFoundError:
            self.cleanup_deferred = False
        else:
            if read_object(local_file(self.control, hold.name)) != policy:
                raise ValueError("The deferred download cleanup policy does not match the scope")
            self.cleanup_deferred = True
        self.cleanup_enabled = cleanup_enabled and (cleanup_only or not self.cleanup_deferred)
        if progress:
            progress(f"Checking prior official records for {len(self.points)} points")
        self.history = read_object(legacy) if legacy is not None else {}
        if self.history and (self.history.get("schema") != 1 or self.history.get("scope") != scope.name):
            raise ValueError("Prior completion records belong to another authorized campaign")
        seed_sha256 = digest(legacy) if legacy is not None else None
        proof_index = PriorOfficial(root) if self.history else None
        self.state_path = self.control / "checkpoint.json"
        self.receipt_cache = {}
        self.list_cache = {}
        self.sample = None
        if self.state_path.exists():
            self.state = read_object(self.state_path)
            if (self.state.get("schema"), self.state.get("scope_sha256"), self.state.get("seed_sha256")) != (
                    1, digest(scope), seed_sha256):
                raise ValueError("The approved collection plan has changed")
            for point in self.points:
                complete = self.point_state(point)["complete"]
                if complete and complete.get("historical") and complete != import_point(folder, root, point, self.history, proof_index):
                    raise ValueError("Previously accepted results differ from the retained scope and receipts")
            intent = self.state["intent"]
            if intent and intent.get("inbox") not in (None, str(self.inbox)):
                raise ValueError(f"An export is pending in the registered download directory: {intent['inbox']}")
        else:
            self.state = {"schema": 1, "scope_sha256": digest(scope), "seed_sha256": seed_sha256, "points": {},
                          "errors": {}, "intent": None, "blocked": None, "global_retry_at": 0,
                          "blank_points": [], "publications": {}, "last_event": None}
            for point in self.points:
                reused = import_point(folder, root, point, self.history, proof_index)
                self.state["points"][point["key"]] = {"closed_irs": {}, "details": {}, "complete": reused}
            self.save()
        if cleanup_only and self.cleanup_deferred and (
                self.state["intent"] or self.state["blocked"] or
                not all(self.point_state(p)["complete"] for p in self.points)):
            raise ValueError("Cannot run deferred cleanup before all points close")
        self.existing = {}
        for directory in folder.glob("iab-*"):
            if not (directory / "run.json").is_file():
                continue
            run, job = capture_run(directory, root)
            if job["track"] != "official" or job["method"] != 2:
                continue
            key = (job["parent"]["sha256"], json.dumps(job["query"], sort_keys=True))
            if key in self.existing:
                raise ValueError("More than one IAB run owns the same official query")
            self.existing[key] = run
        for point in self.points:
            status = self.point_state(point)
            if status["closed_irs"]:
                if progress:
                    progress(f"Verifying {point['key']} ({len(status['closed_irs'])} IRs)")
                self.verify_closures(point, status)

    def listing(self, run: Path, job: dict):
        path = local_file(run, "候选索引.json")
        stat = path.stat()
        marker = (stat.st_mtime_ns, stat.st_size, stat.st_ino)
        cached = self.list_cache.get(run)
        if cached is not None and cached[0] == marker:
            return cached[1]
        result = disk_index(run, job)
        self.list_cache[run] = (marker, result)
        return result

    def save(self):
        atomic_json(self.state_path, self.state)

    def point_state(self, point: dict) -> dict:
        return self.state["points"][point["key"]]

    def get_run(self, point: dict, ir: str, *, create=False) -> Path | None:
        query = {**point["query"], "ir": ir}
        key = (point["parent"]["sha256"], json.dumps(query, sort_keys=True))
        if key in self.existing or not create:
            return self.existing.get(key)
        run_name = name_component(f"iab-{point['key']}-{ir}")
        query_file = self.control / f"{run_name}.json"
        atomic_json(query_file, query, immutable=True)
        info = start(argparse.Namespace(
            method=2, parent=Path(point["parent"]["path"]), query=query_file, session=self.folder.name,
            track="official", run_id=run_name, daughter=None,
        ), self.root)
        self.existing[key] = Path(info["run"])
        return self.existing[key]

    def candidate(self, point: dict, ir: str, run: Path) -> dict | None:
        _, job = capture_run(run, self.root)
        index, page = self.listing(run, job)
        evidence = []
        for number, row in enumerate(page.rows, 1):
            path, _ = candidate_path(job, page, row)
            destination = self.root / ARCHIVE / point["parent"]["name"] / "官网" / path
            verified = run / f"receipt-c{number:03d}.json.verified.json"
            if not verified.is_file():
                return {"row": row, "number": number, "total": index["count"], "run": run.name,
                        "candidate_list_sha256": index["sha256"], "destination": str(destination)}
            stat = verified.stat()
            marker = (stat.st_mtime_ns, stat.st_size, stat.st_ino)
            cached = self.receipt_cache.get(verified)
            if cached is None or cached[0] != marker:
                record = check_receipt(run, number, row, destination, self.root)
                fingerprint = digest(verified)
                self.receipt_cache[verified] = (marker, fingerprint)
                origin = read_object(Path(record["receipt"]))
                if "iab_details" in origin:
                    self.remember_archive(f"{point['key']}:{ir}:{number}", row, record)
            else:
                fingerprint = cached[1]
            evidence.append({"number": number, "row": row, "receipt": verified.name, "sha256": fingerprint})
        closure = {"parent_sha256": job["parent"]["sha256"], "query": job["query"],
                   "listing_sha256": index["sha256"], "candidates": evidence}
        proof = run / "iab-closure.json"
        atomic_json(proof, closure, immutable=True)
        self.point_state(point)["closed_irs"][ir] = {
            "path": proof.relative_to(self.folder).as_posix(), "sha256": digest(proof), "historical": False,
        }
        self.save()
        return None

    def action_for(self, point: dict) -> dict | None:
        status = self.point_state(point)
        if status["complete"]:
            self.clean_point(point)
            return None
        base = {"point": point["key"], "parent": point["parent"], "query": point["query"]}
        if "menu" not in status:
            return {**base, "kind": "menu", "id": f"{point['key']}:menu"}
        menu_file = checked_reference(self.control, status["menu"]["path"], status["menu"]["sha256"])
        options = IrOptions(menu_file.read_text(encoding="utf-8")).options
        if not options or options != status["menu"]["options"]:
            raise ValueError("Frozen official IR options changed")
        for option in options:
            ir = option["ir"]
            if ir in status["closed_irs"]:
                continue
            imported = import_ir(self.folder, self.root, point, ir, self.history)
            if imported:
                proof = local_file(self.folder, imported)
                status["closed_irs"][ir] = {"path": imported, "sha256": digest(proof), "historical": True}
                self.save()
                continue
            info = {**base, "option": option, "menu_options": [entry["value"] for entry in options]}
            run = self.get_run(point, ir)
            if run is None or not (run / "候选索引.json").is_file():
                return {**info, "kind": "list", "id": f"{point['key']}:list:{ir}"}
            candidate = self.candidate(point, ir, run)
            if candidate is not None:
                action = {**info, **candidate, "kind": "candidate",
                          "id": f"{point['key']}:{ir}:{candidate['number']}"}
                self.reconcile(action)
                # A process can stop after receiving the last byte and before publication.
                self.publish_if_ready(action)
                if (run / f"receipt-c{candidate['number']:03d}.json.verified.json").is_file():
                    return self.action_for(point)
                action["received"] = list(self.received(action))
                action["details"] = action["id"] in status["details"]
                pending = self.state["intent"]
                action["intent"] = ({key: pending.get(key) for key in (
                    "role", "browser", "status", "targets_before", "export_url", "new_tab", "unmatched_download_event",
                )}
                                    if pending and pending["action"] == action["id"] else None)
                cache = self.control / "assets"
                action["cached_assets"] = [p.stem for p in sorted(cache.glob("*.bin"))]
                action["roster"] = [item["row"] for item in self.listing(run, capture_run(run, self.root)[1])[0]["candidates"]]
                return action
        status["complete"] = {"offered": [option["ir"] for option in options], "closed_at": now(),
                              "download_cleanup_required": True}
        try:
            receipts = self.verify_closures(point, status)
        except (KeyError, OSError, ValueError):
            status["complete"] = None
            raise
        self.save()
        self.clean_point(point, receipts=receipts)
        return None

    def verify_closures(self, point: dict, status: dict) -> list[tuple[Path, dict]]:
        menu = status["menu"]
        source = checked_reference(self.control, menu["path"], menu["sha256"])
        offered = [option["ir"] for option in IrOptions(source.read_text(encoding="utf-8")).options]
        closures = status["closed_irs"]
        if not set(closures) <= set(offered):
            raise ValueError("Closed IRs differ from the frozen official menu")
        if status["complete"] and not status["complete"].get("historical") and (
                status["complete"]["offered"] != offered or set(closures) != set(offered)):
            raise ValueError("Point closure lacks one or more actual official IRs")
        receipts = []
        for ir, item in closures.items():
            proof = checked_reference(self.folder, item["path"], item["sha256"])
            if item["historical"]:
                if import_ir(self.folder, self.root, point, ir, self.history, receipts) != item["path"]:
                    raise ValueError("Earlier IR completion no longer matches its accepted receipts")
                continue
            run = self.get_run(point, ir)
            if run is None or proof.parent != run:
                raise ValueError("IR completion refers to a different capture run")
            _, job = capture_run(run, self.root)
            index, page = disk_index(run, job)
            registered = read_object(proof)
            if (registered["parent_sha256"] != job["parent"]["sha256"] or registered["query"] != job["query"]
                    or registered["listing_sha256"] != index["sha256"]
                    or [item["row"] for item in registered["candidates"]] != page.rows):
                raise ValueError("IR closure differs from the actual official roster or query")
            for number, candidate in enumerate(registered["candidates"], 1):
                path, _ = candidate_path(job, page, candidate["row"])
                destination = self.root / ARCHIVE / point["parent"]["name"] / "官网" / path
                verified = checked_reference(run, candidate["receipt"], candidate["sha256"])
                receipts.append((run, check_receipt(run, number, candidate["row"], destination, self.root, verified)))
        return receipts

    def clean_point(self, point: dict, *, receipts=None, force=False) -> None:
        status = self.point_state(point)
        complete = status["complete"]
        if (not self.cleanup_enabled or not complete or complete.get("historical")
                or not (force or complete.get("download_cleanup_required") or status.get("download_cleanup"))):
            return
        prior = status.get("download_cleanup", {})
        if prior.get("inbox") != str(self.inbox):
            prior = {}
        if prior and (not prior["pending"] or not force and
                      (prior["attempts"] >= 3 or self.clock() < prior["retry_at"])):
            return
        if receipts is None:
            receipts = self.verify_closures(point, status)
        inbox_id = sha256(str(self.inbox).encode("utf-8")).hexdigest()[:16]
        path = self.control / "download-cleanup" / f"{point['key']}-{inbox_id}.json"
        if path.resolve() != path:
            raise ValueError("The cleanup receipt path is indirect")
        path.parent.mkdir(exist_ok=True)
        previous_report = read_object(path) if path.is_file() else {}
        removed = {item["transfer_key"]: item for item in previous_report.get("files", ())
                   if item["state"] == "removed"}
        report = cleanup_downloads(self.root, self.inbox, receipts)
        report["files"] = [removed.get(item.get("transfer_key"), item) if item["state"] == "already_absent" else item
                           for item in report["files"]]
        atomic_json(path, {**report, "query": point["query"], "parent_sha256": point["parent"]["sha256"]})
        states = [item["state"] for item in report["files"]]
        attempts = prior.get("attempts", 0) + 1
        status["download_cleanup"] = {
            "inbox": report["inbox"], "receipt": path.relative_to(self.control).as_posix(), "sha256": digest(path),
            "pending": states.count("retry_local_io"), "removed": states.count("removed"),
            "retained": sum(state.startswith("retained") for state in states),
            "attempts": attempts, "retry_at": self.clock() + RETRY_SECONDS[min(attempts - 1, len(RETRY_SECONDS) - 1)],
        }
        self.save()

    def next(self) -> dict:
        if self.state["blocked"]:
            return {"kind": "blocked", **self.state["blocked"]}
        if self.state["global_retry_at"] > self.clock():
            return {"kind": "waiting", "retry_at": self.state["global_retry_at"], "reason": "official_retry"}
        waiting, holds = [], []
        for point in self.points:
            action = self.action_for(point)
            if action is None:
                continue
            if self.state["intent"] and self.state["intent"]["action"] != action["id"]:
                continue
            error = self.state["errors"].get(action["id"], {})
            if error.get("code") == "invalid_query":
                holds.append(error)
                continue
            if error.get("retry_at", 0) > self.clock():
                waiting.append(error["retry_at"])
                continue
            return action
        if self.state["intent"] and not waiting:
            raise ValueError("Pending browser download no longer maps to the registered candidate")
        if waiting:
            return {"kind": "waiting", "retry_at": min(waiting), "reason": "official_retry"}
        return {"kind": "blocked", "reason": "invalid_query", "points": holds} if holds else {"kind": "done"}

    def point_for(self, action: dict) -> dict:
        return next(p for p in self.points if p["key"] == action["point"])

    def slot(self, action: dict) -> Path:
        return self.folder / action["run"] / "downloads" / f"c{action['number']:03d}-attempt-01"

    def received(self, action: dict) -> dict:
        slot = self.slot(action)
        result = {}
        for role in DOWNLOADS:
            path = slot / RESULT_FILES[role]
            if not path.exists():
                run = slot.parent.parent
                self.finish_direct(run, path, run / "download_receipts" / slot.name / (path.name + ".json"))
            if path.is_file():
                note = check_transfer_receipt(slot.parent.parent, path, digest(path), "official")
                if note is None:
                    raise ValueError(f"Missing transfer receipt for {role}")
                result[role] = note
        return result

    @staticmethod
    def recent_partials(inbox: Path, clicked):
        with scandir(inbox) as files:
            for entry in files:
                if entry.name.casefold().endswith((".crdownload", ".part", ".download")):
                    try:
                        stat = entry.stat(follow_symlinks=False)
                    except FileNotFoundError:
                        continue
                    if S_ISREG(stat.st_mode) and stat.st_mtime >= clicked.timestamp():
                        yield stat

    def has_recent_partial(self, clicked) -> bool:
        return next(self.recent_partials(self.inbox, clicked), None) is not None

    @staticmethod
    def download_name(role: str):
        export = Path(RESULT_FILES[role])
        duplicate = r"(?: \([0-9]+\)| - [0-9]{4}-[0-9]{2}-[0-9]{2}T[0-9]{6}(?:\.[0-9]{3})?)?"
        return re.compile(re.escape(export.stem) + duplicate + re.escape(export.suffix), re.I)

    @classmethod
    def scan_downloads(cls, inbox: Path, role: str) -> dict:
        pattern = cls.download_name(role)
        files = {}
        with scandir(inbox) as entries:
            for entry in entries:
                if pattern.fullmatch(entry.name):
                    try:
                        stat = (inbox / entry.name).lstat()
                    except FileNotFoundError:
                        continue
                    if S_ISREG(stat.st_mode):
                        files[entry.name] = stat
        return files

    def matching_downloads(self, role: str) -> dict:
        return self.scan_downloads(self.inbox, role)

    def direct_export(self, action: dict, event_id: str, event: dict) -> None:
        """Submit only the observed distortion form, directly to its registered BYU endpoint."""
        from requests import RequestException
        from capture_http import OfficialResponseError, Reply, Website, restore_reply

        page = event["page"]
        browser = observation(page)
        role = event["role"]
        run = self.folder / action["run"]
        job = capture_run(run, self.root)[1]
        listing = self.listing(run, job)[0]
        todo = [r for r in DOWNLOADS if r not in self.received(action)]
        if (not todo or role != todo[0] or event["row"] != action["row"]
                or action["id"] not in self.point_state(self.point_for(action))["details"]
                or browser["source_url"] != listing["url"] or not re.fullmatch("[a-f0-9]{32}", event_id)):
            raise ValueError("Export does not match the next role on the frozen candidate")
        prior = self.state["intent"]
        if prior and (prior["status"] != "ready_to_retry" or prior["action"] != action["id"] or prior["role"] != role):
            raise ValueError("Resolve the original pending export first")
        slot = self.slot(action)
        target = slot / RESULT_FILES[role]
        attempt = slot / ("response-" + event_id)
        note = run / "download_receipts" / slot.name / (target.name + ".json")
        if attempt.resolve() != attempt or note.resolve() != note or target.exists() or target.is_symlink():
            raise ValueError("Use a fresh candidate destination in this campaign")
        source = attempt / "distortion.html"
        if page.get("http_status", 200) != 200:
            raise ValueError("The observed distortion did not return an official success response")
        original = browser_document(page, browser)
        write_once(attempt / "dom.html", page["html"].encode("utf-8"))
        write_once(source, original if original is not None else page["html"].encode("utf-8"))
        check_direct_form(source, browser["source_url"], action["row"], role, job["query"])
        if original is not None:
            from capture import compact
            if compact(action["row"]) not in compact(" ".join(Page(attempt / "dom.html").text)):
                raise ValueError("Original response and observed browser candidate differ")
        submitted = Reply(source, {"url": browser["source_url"], "sha256": digest(source)})
        raw = attempt / (target.name + ".part")
        if self.site is None:
            self.site = Website()
        self.state["intent"] = None
        try:
            reply = restore_reply(raw) if raw.exists() else self.site.export(submitted, role, raw)
        except OfficialResponseError as exc:
            code = ("rate_limited" if exc.status == 429 else "temporary_http" if 500 <= exc.status < 600
                    else "forbidden" if exc.status in (401, 403) else "download_unresolved")
            delay = read_object(raw.with_name(raw.name + ".http.json")).get("retry_after")
            self.failed(action, event_id, {"code": code, "message": str(exc),
                                          "retry_after_seconds": float(delay) if str(delay).isdigit() else None})
            return
        except RequestException as exc:
            self.failed(action, event_id, {"code": "network", "message": str(exc)})
            return
        try:
            check_export_header(role, raw.read_text("utf-8-sig"))
        except ValueError as exc:
            self.failed(action, event_id, {"code": "download_unresolved", "message": str(exc)})
            return
        meta = raw.with_name(raw.name + ".http.json")
        receipt = {"transfer": "browser_form_http", "role": role, "row": action["row"],
                   "source": str(source), "destination": str(target), "track": job["track"],
                   "browser": browser, "recorded_at": now(), "form": source.relative_to(run).as_posix(),
                   "form_sha256": submitted.record["sha256"], "response": meta.relative_to(run).as_posix(),
                   "response_sha256": digest(meta), "bytes": reply.record["bytes"], "sha256": reply.record["sha256"]}
        check_direct_transfer(run, receipt, target.name, digest(raw))
        atomic_json(note, receipt, immutable=True)
        self.finish_direct(run, target, note)
        self.success(action)

    @staticmethod
    def finish_direct(run: Path, target: Path, note: Path):
        # A durable receipt may have reached disk just before a crash or sharing violation.
        if target.exists() or not note.is_file():
            return
        record = read_object(local_file(run, note.relative_to(run).as_posix()))
        if record.get("transfer") != "browser_form_http":
            return
        raw = local_file(run, record["response"].removesuffix(".http.json"))
        if (raw.parent.parent != target.parent or raw.name != target.name + ".part"
                or Path(record["destination"]) != target or raw.stat().st_size != record["bytes"]
                or digest(raw) != record["sha256"] or target.is_symlink() or target.resolve() != target):
            raise ValueError("Interrupted export has changed or moved outside the candidate slot")
        check_direct_transfer(run, record, target.name, record["sha256"])
        # Windows rename is atomic and fails if another writer already claimed the name.
        if os.name == "nt":
            raw.rename(target)
        else:
            os.link(raw, target)
            raw.unlink()

    def prepare_download(self, action: dict, packet: dict):
        status = self.point_state(self.point_for(action))
        role, browser = packet["role"], observation(packet["browser"])
        missing = [role for role in DOWNLOADS if role not in self.received(action)]
        if not missing or role != missing[0] or action["id"] not in status["details"]:
            raise ValueError("Receipt state does not permit this download")
        if packet["row"] != action["row"]:
            raise ValueError("Download reservation does not identify the frozen candidate")
        run = self.folder / action["run"]
        receipt = self.listing(run, capture_run(run, self.root)[1])[0]
        if browser["source_url"] != receipt["url"]:
            raise ValueError("Browser download is outside the frozen candidate's official source")
        export = {
            "targets_before": packet.get("targets_before"), "export_url": packet.get("export_url"),
            "new_tab": packet.get("new_tab", False),
        }
        if self.require_browser_scope and export["targets_before"] is None:
            raise ValueError("Load the current browser driver before reserving any new export")
        if export["targets_before"] is not None and (
            not isinstance(export["targets_before"], list)
            or not all(type(tab) is int and tab > 0 for tab in export["targets_before"])
            or browser["tab_id"] not in export["targets_before"]
            or not official_url(export["export_url"] or "")
            or type(export["new_tab"]) is not bool
        ):
            raise ValueError("The export observation does not identify the actual browser targets")
        prior = self.state["intent"]
        if prior:
            if prior["action"] == action["id"] and prior["role"] == role:
                if prior.get("status") != "ready_to_retry":
                    raise ValueError("The prior browser submission is still under reconciliation")
                prior["trials"].append(browser)
                prior.update(browser=browser, opened_at=self.clock(), status="still_waiting", **export)
                prior.pop("browser_checked", None)
                prior.pop("failed_attempt", None)
                prior.pop("retry_confirmed", None)
                prior.pop("unmatched_download_event", None)
                prior.pop("retry_at", None)
                return
            raise ValueError("A different download is still awaiting confirmation")
        self.state["intent"] = {
            "action": action["id"], "role": role, "browser": browser, "opened_at": self.clock(),
            "before": sorted(self.matching_downloads(role)), "trials": [browser], "inbox": str(self.inbox), **export,
        }

    def download_intent(self, action: dict, event: dict) -> dict:
        intent = self.state["intent"]
        expected = {"role": intent["role"], "after": intent["browser"]["after"]} if intent else None
        if not intent or intent["action"] != action["id"] or event.get("download") != expected:
            raise ValueError("The browser observation is not bound to the original export attempt")
        return intent

    def observe_download(self, action: dict, event: dict) -> None:
        intent = self.download_intent(action, event)
        path = Path(event["path"])
        if (not path.is_absolute() or path.parent != self.inbox or path.resolve() != path
                or not self.download_name(intent["role"]).fullmatch(path.name)):
            intent["unmatched_download_event"] = True
            return
        trial = intent["trials"][-1]
        old = trial.setdefault("download_event_path", str(path))
        if old != str(path):
            raise ValueError("More than one browser event claims this export attempt")
        intent["browser"]["download_event_path"] = str(path)

    def reconcile(self, action: dict):
        intent = self.state["intent"]
        if not intent or intent["action"] != action["id"]:
            return
        received = self.received(action)
        if intent["role"] not in received:
            if "inbox" not in intent:
                known = {Path(read_object(note)["source"]).parent for note in received.values()}
                if known != {self.inbox}:
                    intent["status"] = "verify_source_inbox"
                    return
                intent["inbox"] = str(self.inbox)
                self.save()
            clicked = browser_action_time(intent["trials"][0])
            fresh = {}
            confirmed_events = set()
            observed = {Path(entry["download_event_path"]).name.casefold(): entry for entry in intent["trials"]
                        if "download_event_path" in entry}
            for name, stat in self.matching_downloads(intent["role"]).items():
                trial = observed.get(name.casefold())
                if not stat.st_size:
                    continue
                if trial and browser_download_is_new(stat, browser_action_time(trial), has_download_event=True):
                    confirmed_events.add(name)
                    fresh[name] = download_identity(stat)
                elif name not in intent["before"] and browser_download_is_new(
                    stat, clicked, has_download_event=False,
                ):
                    fresh[name] = download_identity(stat)
            waiting_for_event = bool(observed and not confirmed_events)
            if (waiting_for_event or not fresh or len(fresh) > len(intent["trials"])
                    or (intent.get("failed_attempt") and not confirmed_events)):
                self.sample = None
                intent["status"] = "ambiguous" if fresh and not waiting_for_event else "still_waiting"
                if ((not fresh or waiting_for_event) and self.clock() >= intent["opened_at"] + DOWNLOAD_GRACE
                        and not self.has_recent_partial(clicked)):
                    if observed or intent.get("unmatched_download_event"):
                        intent["status"] = "download_event_missing"
                    else:
                        intent["status"] = ("ready_to_retry" if intent.get("retry_confirmed")
                                            else "check_browser_download")
                return
            current = (action["id"], intent["role"], sorted(fresh.items()))
            if self.sample is None or self.sample[0] != current:
                self.sample = (current, self.clock())
                return
            if self.clock() - self.sample[1] < DOWNLOAD_STABLE:
                return
            if self.has_recent_partial(clicked):
                intent["status"] = "still_waiting"
                return
            if intent.get("targets_before") is not None and not intent.get("browser_checked"):
                intent["status"] = "verify_browser"
                return
            run = self.folder / action["run"]
            copies = []
            chosen = min(fresh, key=lambda name: (name not in confirmed_events, fresh[name]["modified_ns"], name))
            if len(fresh) > 1:
                for name, identity in fresh.items():
                    path = local_file(self.inbox, name)
                    h = digest(path)
                    if download_identity(path.stat()) != identity:
                        self.sample = None
                        return
                    copies.append({"source": str(path), "source_identity": identity, "bytes": identity["bytes"],
                                   "sha256": h})
                if len({entry["sha256"] for entry in copies}) != 1:
                    intent["status"] = "ambiguous"
                    return
                originals = run / "snapshots-iab" / f"c{action['number']:03d}-{intent['role']}-equivalent-downloads.json"
                atomic_json(originals, {"role": intent["role"], "candidate_row": action["row"],
                                         "trials": intent["trials"],
                                         "files": {Path(entry["source"]).name: entry["sha256"] for entry in copies}},
                            immutable=True)
            trial = observed.get(chosen.casefold()) if chosen in confirmed_events else None
            original = trial or intent["trials"][0]
            browser = {key: original[key] for key in ("tab_id", "source_url", "after")}
            if trial:
                browser["download_event_path"] = trial["download_event_path"]
            receive(argparse.Namespace(run=run, inbox=self.inbox, slot=self.slot(action).name,
                                       browser_name=chosen, save_as=RESULT_FILES[intent["role"]],
                                        after=browser["after"], browser_file=browser, keep_source=True,
                                        expected_sha256=copies[0]["sha256"] if copies else None,
                                        retain_original=bool((copies or intent.get("unmatched_download_event")) and not trial),
                                        equivalent_sources=[entry for entry in copies
                                                            if Path(entry["source"]).name in confirmed_events - {chosen}],
                                        retained_equivalents=sorted(set(fresh) - confirmed_events - {chosen})),
                    self.root)
        self.state["intent"] = None
        self.sample = None
        self.save()

    def publish_if_ready(self, action: dict):
        point = self.point_for(action)
        status = self.point_state(point)
        reference = status["details"].get(action["id"])
        if reference is None or set(self.received(action)) != set(DOWNLOADS):
            return
        run = self.folder / action["run"]
        _, job = capture_run(run, self.root)
        index, listing = disk_index(run, job)
        recheck_details(run, reference)
        if index["sha256"] != action["candidate_list_sha256"] or listing.rows[action["number"] - 1] != action["row"]:
            raise ValueError("The actual archived row differs from the queued candidate")
        receipt = run / f"receipt-c{action['number']:03d}.json"
        browser = {key: reference["browser"][key] for key in ("tab_id", "source_url", "after")}
        payload = {"source_url": index["url"], "uploaded_parent": point["parent"]["name"],
                   "candidate_row": action["row"], "result_page": index["source"], "details_browser_file": browser,
                   "files": {**{role: (self.slot(action) / RESULT_FILES[role]).relative_to(run).as_posix()
                                 for role in DOWNLOADS}, "details": reference["details_path"]},
                   "iab_details": reference}
        direct = [path.relative_to(run).as_posix() for path in self.received(action).values()
                  if read_object(path).get("transfer") == "browser_form_http"]
        if direct:
            payload["direct_exports"] = direct
        captured = index.get("browser_capture", {})
        if "context" in captured:
            payload["iab_listing"] = {"context": captured["context"], "sha256": captured["context_sha256"]}
        atomic_json(receipt, payload, immutable=True)
        record = archive(run, receipt, self.root)
        self.remember_archive(action["id"], action["row"], record)
        self.success(action)
        self.save()

    def remember_archive(self, action_id: str, row: str, record: dict):
        value = {"at": record["archived_at"], "destination": record["destination"], "row": row}
        self.state["publications"][action_id] = value
        if value["at"] >= self.state.get("last_archive", {}).get("at", ""):
            self.state["last_archive"] = value

    def success(self, action: dict):
        self.state["errors"].pop(action["id"], None)
        self.state["blank_points"] = []

    def failed(self, action: dict, event_id: str, event: dict):
        code = event["code"]
        if code not in RETRYABLE | EXPLICIT_BLOCK | {"rate_limited", "invalid_query"}:
            raise ValueError("Unknown live browser failure")
        packet = event.get("page")
        previous = self.state["errors"].get(action["id"], {}).get("attempts", 0)
        delay = RETRY_SECONDS[min(previous, len(RETRY_SECONDS) - 1)]
        if code == "rate_limited":
            wait = event.get("retry_after_seconds")
            delay = max(delay, wait if type(wait) in (int, float) and isfinite(wait) and wait >= 0 else 120)
        record = {"action": action["id"], "attempts": previous + 1, "code": code, "at": now(),
                  "retry_at": self.clock() + delay, "message": str(event.get("message", ""))[:400]}
        if "download" in event:
            record["download"] = event["download"]
        directory = self.control / "failures"
        if packet:
            record["browser"] = observation(packet)
            if type(packet.get("http_status")) is int and 100 <= packet["http_status"] <= 599:
                record["http_status"] = packet["http_status"]
            if code == "rate_limited":
                record["retry_after_seconds"] = event.get("retry_after_seconds")
            for key, extension in (("html", "html"), ("mhtml", "mhtml")):
                if packet.get(key):
                    path = directory / f"{event_id}.{extension}"
                    write_once(path, packet[key].encode("utf-8"))
                    record[key] = {"path": path.name, "sha256": digest(path)}
        path = directory / f"{event_id}.json"
        if path.is_file():
            record = read_object(path)
            if record["action"] != action["id"] or record["code"] != code:
                raise ValueError("A browser failure ticket has another meaning")
        else:
            atomic_json(path, record, immutable=True)
        self.state["errors"][action["id"]] = record
        if code in EXPLICIT_BLOCK:
            self.state["blocked"] = {"reason": code, "action": action["id"], "evidence": event_id,
                                     "sha256": digest(path)}
        elif code == "rate_limited":
            self.state["global_retry_at"] = record["retry_at"]
        elif code in {"blank", "network", "temporary_http"}:
            points = self.state["blank_points"]
            if action["point"] not in points:
                points.append(action["point"])
            if len(points) > 1:
                self.state["global_retry_at"] = self.clock() + max(delay, 300)

    def resume_after_block(self, ticket: str) -> None:
        blocked = self.state["blocked"]
        if blocked is None or blocked["evidence"] != ticket or not re.fullmatch(r"[0-9a-f]{32}", ticket):
            raise ValueError("Use the exact recorded blocker after confirming the browser can resume")
        record = local_file(self.control, f"failures/{ticket}.json")
        failure = read_object(record)
        fingerprint = digest(record)
        if (failure["action"] != blocked["action"] or failure["code"] != blocked["reason"]
                or fingerprint != blocked.get("sha256", fingerprint)):
            raise ValueError("The original blocker record changed")
        atomic_json(self.control / "resume" / f"{ticket}.json",
                    {"blocker": blocked, "sha256": fingerprint, "prior_download": self.state["intent"]},
                    immutable=True)
        self.state["errors"].pop(blocked["action"], None)
        intent = self.state["intent"]
        if intent and intent["action"] == blocked["action"]:
            intent["retry_at"] = self.clock()
            intent.pop("failed_attempt", None)
            intent["inbox"] = str(self.inbox)
            intent["retry_confirmed"] = True
            for trial in (*intent["trials"], intent["browser"]):
                trial.pop("download_event_path", None)
        self.state["blocked"] = None
        self.save()

    def apply(self, action: dict, event_id: str, event: dict):
        if event["action"] != action.get("id"):
            raise ValueError("The browser confirmation is stale or belongs to another candidate")
        point = self.point_for(action)
        status = self.point_state(point)
        kind = event["kind"]
        if kind == "failure":
            intent = self.download_intent(action, event) if self.state["intent"] else None
            self.failed(action, event_id, event)
            if intent and event["code"] not in EXPLICIT_BLOCK:
                intent["retry_at"] = self.state["errors"][action["id"]]["retry_at"]
                intent["failed_attempt"] = event_id
                intent["retry_confirmed"] = True
        elif kind == "menu" and action["kind"] == "menu":
            packet = event["page"]
            browser = observation(packet)
            if event["query"] != point["query"]:
                raise ValueError("Browser controls differ from the registered k query")
            options = IrOptions(packet["html"]).options
            if not options or len({option["ir"] for option in options}) != len(options):
                raise ValueError("Official single-IR menu is empty or ambiguous")
            name = f"menus/{point['key']}-{event_id}.html"
            write_once(self.control / name, packet["html"].encode("utf-8"))
            menu_page = Page(self.control / name)
            controls = accepted_fields(menu_page, packet["html"], packet.get("fields", {}), point["query"], listing=False)
            check_method2_k_context({**point["query"], "ir": options[0]["ir"]}, menu_page)
            status["menu"] = {"path": name, "sha256": digest(self.control / name), "options": options,
                              "submitted_query": event["query"], "browser": browser,
                              "observed_fields": controls}
            self.success(action)
        elif kind == "list" and action["kind"] == "list":
            run = self.get_run(point, action["option"]["ir"], create=True)
            _, job = capture_run(run, self.root)
            freeze_listing(run, job, event["page"], event_id)
            self.success(action)
        elif kind == "details" and action["kind"] == "candidate":
            if event["row"] != action["row"]:
                raise ValueError("Obtain details from the exact frozen candidate")
            run = self.folder / action["run"]
            job = capture_run(run, self.root)[1]
            index, listing = self.listing(run, job)
            if event["page"]["source_url"] != index["url"]:
                raise ValueError("Details were captured on another official source")
            _, identity = candidate_path(job, listing, action["row"])
            package = run / "iab-details" / f"c{action['number']:03d}"
            status["details"][action["id"]] = stage_details(run, package, self.control / "assets",
                                                           event["page"], event_id, identity)
            self.success(action)
        elif kind == "direct_export" and action["kind"] == "candidate":
            self.direct_export(action, event_id, event)
        elif kind == "prepare_download" and action["kind"] == "candidate":
            if self.require_browser_scope:
                raise ValueError("Use the current browser driver with project-local direct_export")
            self.prepare_download(action, event)
        elif kind == "download_observed" and action["kind"] == "candidate":
            self.observe_download(action, event)
            if self.state["intent"]["browser"].get("download_event_path"):
                self.state["intent"]["browser_checked"] = True
        elif kind == "download_checked" and action["kind"] == "candidate":
            intent = self.download_intent(action, event)
            if intent["status"] != "verify_browser" or self.sample is None:
                raise ValueError("Check the actual pending browser download before accepting its file")
            intent["browser_checked"] = True
        elif kind == "download_missing" and action["kind"] == "candidate":
            intent = self.state["intent"]
            if (not intent or intent["action"] != action["id"] or intent.get("status") != "check_browser_download"
                    or event.get("verified_no_download") is not True or self.sample is not None
                    or self.has_recent_partial(browser_action_time(intent["trials"][0]))):
                raise ValueError("The browser download must be checked before the retry is scheduled")
            attempt = {"role": intent["role"], "after": intent["browser"]["after"]}
            if (intent.get("targets_before") is not None or "download" in event) and event.get("download") != attempt:
                raise ValueError("The absence observation is not bound to the original export attempt")
            if self.state["errors"].get(action["id"], {}).get("attempts", 0) >= len(RETRY_SECONDS):
                self.failed(action, event_id, {**event, "code": "download_unresolved", "download": attempt})
            else:
                self.failed(action, event_id, {**event, "code": "download_missing", "download": attempt})
                intent["retry_at"] = self.state["errors"][action["id"]]["retry_at"]
                intent["retry_confirmed"] = True
        else:
            raise ValueError("Unexpected browser confirmation for the pending step")
        self.state["last_event"] = {"id": event_id, "at": now(), "kind": kind}
        self.save()

    def status(self) -> dict:
        action = self.next()
        points_complete = sum(bool(p["complete"]) for p in self.state["points"].values())
        cleanup = [p["download_cleanup"] for p in self.state["points"].values() if "download_cleanup" in p]
        pending = [item for item in cleanup if item["inbox"] == str(self.inbox) and item["pending"]]
        if self.cleanup_enabled and action["kind"] == "done" and pending:
            retry = [item["retry_at"] for item in pending if item["attempts"] < 3]
            action = ({"kind": "waiting", "reason": "download_cleanup", "retry_at": min(retry)} if retry
                      else {"kind": "blocked", "reason": "download_cleanup", "receipts": [p["receipt"] for p in pending]})
        return {"action": action, "points_total": len(self.points), "points_complete": points_complete,
                "groups_archived": len(self.state["publications"]), "last_archive": self.state.get("last_archive"),
                "last_event": self.state["last_event"],
                "download_cleanup": {"deferred": self.cleanup_deferred, "pending": sum(item["pending"] for item in pending),
                                     "retained": sum(item["retained"] for item in cleanup)}}


def inspect_download(control: Path, inbox: Path, *, clock=time.time) -> dict:
    """Observe the locked worker's current attempt without changing its state or starting a worker."""
    path = local_file(control, "checkpoint.json")
    data = read_object(path)
    intent = data["intent"]
    if not intent:
        return {"pending": False, "missing": False}
    if intent.get("inbox") != str(inbox):
        raise ValueError("Use the registered download inbox for this attempt")
    role = intent["role"]
    clicked = browser_action_time(intent["trials"][0])
    partials = list(Campaign.recent_partials(inbox, clicked))
    new = set(Campaign.scan_downloads(inbox, role)) - set(intent["before"])
    status = read_object(local_file(control, "status.json"))
    action = status["action"]
    current = action.get("intent") or {}
    after = intent["browser"]["after"]
    observed_at = clock()
    live = 0 <= observed_at - status.get("heartbeat", 0) <= 20
    same = (read_object(path)["intent"] == intent and action.get("id") == intent["action"]
            and current.get("role") == role and current["browser"]["after"] == after)
    missing = (live and same and not data["blocked"] and not partials and not new
               and current["status"] == "check_browser_download" and not intent.get("unmatched_download_event")
               and not any(trial.get("download_event_path") for trial in intent["trials"]))
    return {"pending": True, "live": live, "same_attempt": same, "observed_at": observed_at,
            "action": intent["action"], "role": role, "after": after, "status": current.get("status"),
            "new_count": len(new), "partial_count": len(partials), "partial_bytes": sum(s.st_size for s in partials),
            "last_write": max((s.st_mtime for s in partials), default=None), "missing": missing}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--session", required=True)
    parser.add_argument("--inbox", type=Path, help="Legacy intake directory inside CRIS_download only")
    parser.add_argument("--defer-cleanup", action="store_true",
                        help="Keep browser originals across restarts until explicit cleanup after final review")
    parser.add_argument("--previous-progress", default=None, help="Prior official progress JSON in this session, if different from 采集进度.json")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--once", action="store_true", help="Check the authorized next action without cleaning downloads")
    mode.add_argument("--inspect-download", action="store_true",
                      help="Read the current attempt and download counts without taking the campaign lock")
    mode.add_argument("--cleanup-only", action="store_true", help="Clean receipt-backed downloads for closed points only")
    mode.add_argument("--resume-confirmed", metavar="EVIDENCE_ID",
                      help="Resume after the recorded access or download blocker was confirmed resolved")
    args = parser.parse_args()
    if args.defer_cleanup and (args.cleanup_only or args.once or args.inspect_download):
        parser.error("--defer-cleanup requires a collection worker")
    folder = session_directory(ROOT, args.session)
    if args.inspect_download:
        print(json.dumps(inspect_download(folder / "iab-campaign", download_inbox(args.inbox, ROOT))))
        return 0
    previous = folder / "采集进度.json"
    legacy = (local_file(folder, name_component(args.previous_progress)) if args.previous_progress
              else local_file(folder, previous.name) if previous.exists() else None)
    from iab_transport import work

    control = folder / "iab-campaign"
    control.mkdir(exist_ok=True)
    with batch_lock(folder):
        campaign = Campaign(ROOT, folder, args.inbox, legacy=legacy, cleanup_enabled=not args.once,
                            require_browser_scope=True, defer_cleanup=args.defer_cleanup,
                            cleanup_only=args.cleanup_only,
                            progress=None if args.once else lambda message: print(message, flush=True))
        if args.resume_confirmed:
            campaign.resume_after_block(args.resume_confirmed)
        if args.cleanup_only:
            for point in campaign.points:
                campaign.clean_point(point, force=True)
            pending = sum(state.get("download_cleanup", {}).get("pending", 0)
                          for state in campaign.state["points"].values()
                          if state.get("download_cleanup", {}).get("inbox") == str(campaign.inbox))
            print(f"Pending original downloads: {pending}", flush=True)
            return 2 if pending else 0
        if args.once:
            print(json.dumps(campaign.status(), ensure_ascii=True))
        else:
            try:
                work(campaign)
            finally:
                if campaign.site is not None:
                    campaign.site.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
