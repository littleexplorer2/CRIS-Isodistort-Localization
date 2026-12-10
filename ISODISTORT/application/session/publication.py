"""Render, stage and atomically publish immutable export batches."""
from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import tempfile
import threading
from collections.abc import Callable
from contextlib import contextmanager
from dataclasses import asdict
from pathlib import Path

from backend.export import SubgroupExportSpec, render_subgroup_files, subgroup_label
from backend.wrappers import SubgroupInfo
from .contracts import ExportCandidateFailure, ExportPreparationError

_EXPORT_BATCH_SCHEMA = "isodistort.export-batch.v1"
_EXPORT_BATCH_PREFIX = ".isodistort-batch-v1-"
_EXPORT_BATCH_READY_SUFFIX = ".ready"
_EXPORT_BATCH_MANIFEST = ".isodistort-batch.json"
_EXPORT_PUBLISH_THREAD_LOCK = threading.Lock()
_SHA256_RE = re.compile(r"[0-9a-f]{64}")


@contextmanager
def _export_publish_lock(folder_root: Path):
    token = hashlib.sha256(str(folder_root.resolve(strict=False)).casefold().encode("utf-8")).hexdigest()[:16]
    lock_path = folder_root.parent / f".isodistort-publish-{token}.lock"
    with _EXPORT_PUBLISH_THREAD_LOCK, lock_path.open("a+b") as handle:
        handle.seek(0, 2)
        if handle.tell() == 0:
            handle.write(b"\0")
            handle.flush()
        handle.seek(0)
        if os.name == "nt":
            import msvcrt  # noqa: PLC0415

            msvcrt.locking(handle.fileno(), msvcrt.LK_LOCK, 1)
            try:
                yield
            finally:
                handle.seek(0)
                msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK, 1)
        else:
            import fcntl  # noqa: PLC0415

            fcntl.flock(handle.fileno(), fcntl.LOCK_EX)
            try:
                yield
            finally:
                fcntl.flock(handle.fileno(), fcntl.LOCK_UN)


def _file_entries(files: tuple[tuple[str, bytes], ...]) -> list[dict]:
    return [{"name": str(n), "size": len(c), "sha256": hashlib.sha256(c).hexdigest()} for n, c in files]


def _export_batch_manifest(
    method: int,
    rendered_batch: list[tuple[SubgroupExportSpec, tuple[tuple[str, bytes], ...]]],
    folders: list[str],
    root_payloads: tuple[tuple[str, bytes], ...] = (),
) -> bytes:
    payload = {
        "schema": _EXPORT_BATCH_SCHEMA,
        "method": int(method),
        "candidates": [{"folder": f, "files": _file_entries(files)} for (_, files), f in zip(rendered_batch, folders, strict=True)],
        "root_files": _file_entries(root_payloads),
    }
    return (json.dumps(payload, ensure_ascii=True, sort_keys=True, separators=(",", ":")) + "\n").encode("utf-8")


def _ready_export_batch_name(manifest: bytes) -> str:
    return f"{_EXPORT_BATCH_PREFIX}{hashlib.sha256(manifest).hexdigest()[:16]}{_EXPORT_BATCH_READY_SUFFIX}"


def _verify_batch_file(record: object, parent_dir: Path, seen: set[str], *, is_root: bool) -> None:
    prefix = "committed export root file" if is_root else "committed export file"
    if not isinstance(record, dict):
        raise ValueError(f"invalid {'committed export root file' if is_root else 'committed export candidate file'}: {parent_dir}")
    name = record.get("name")
    if not isinstance(name, str) or not name or Path(name).name != name:
        raise ValueError(f"unsafe {'committed export root filename' if is_root else 'committed export filename'}: {name!r}")
    folded = name.casefold()
    if folded in seen or (is_root and folded == _EXPORT_BATCH_MANIFEST.casefold()):
        raise ValueError(f"duplicate {'committed export root filename' if is_root else 'committed export filename'}: {name!r}")
    path = parent_dir / name
    if not path.is_file() or path.is_symlink():
        raise ValueError(f"{prefix} is missing: {path}")
    exp_size, exp_sha = record.get("size"), record.get("sha256")
    bad_meta = (
        not isinstance(exp_size, int) or isinstance(exp_size, bool) or exp_size < 0
        or not isinstance(exp_sha, str) or _SHA256_RE.fullmatch(exp_sha) is None
    )
    if bad_meta:
        raise ValueError(f"{'committed export root file digest changed' if is_root else 'invalid committed export file digest'}: {path}")
    contents = path.read_bytes()
    if len(contents) != exp_size:
        raise ValueError(f"{'committed export root file digest changed' if is_root else 'committed export file size changed'}: {path}")
    if hashlib.sha256(contents).hexdigest() != exp_sha:
        raise ValueError(f"{'committed export root file digest changed' if is_root else 'committed export file hash changed'}: {path}")
    seen.add(folded)


def _ready_export_batch_folders(batch_root: Path) -> set[str]:
    if not batch_root.is_dir() or batch_root.is_symlink():
        raise ValueError(f"committed export batch is not a directory: {batch_root}")
    manifest = (batch_root / _EXPORT_BATCH_MANIFEST).read_bytes()
    if batch_root.name != _ready_export_batch_name(manifest):
        raise ValueError(f"committed export batch manifest does not match its version directory: {batch_root}")
    try:
        decoded = json.loads(manifest.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise ValueError(f"invalid committed export batch manifest: {batch_root}") from exc
    if decoded.get("schema") != _EXPORT_BATCH_SCHEMA:
        raise ValueError(f"unsupported committed export batch manifest: {batch_root}")
    candidates = decoded.get("candidates")
    if not isinstance(candidates, list):
        raise ValueError(f"invalid committed export batch candidates: {batch_root}")
    root_files = decoded.get("root_files", [])
    if not isinstance(root_files, list):
        raise ValueError(f"invalid committed export root file list: {batch_root}")

    folders, occupied = set(), set()
    for rec in root_files:
        _verify_batch_file(rec, batch_root, occupied, is_root=True)
    for cand in candidates:
        if not isinstance(cand, dict):
            raise ValueError(f"invalid committed export batch candidate: {batch_root}")
        folder = cand.get("folder")
        if not isinstance(folder, str) or not folder or Path(folder).name != folder:
            raise ValueError(f"unsafe committed export candidate folder: {folder!r}")
        folded = folder.casefold()
        if folded in occupied:
            raise ValueError(f"duplicate committed export candidate folder: {folder!r}")
        c_root = batch_root / folder
        if not c_root.is_dir() or c_root.is_symlink():
            raise ValueError(f"committed export candidate directory is missing: {c_root}")
        files = cand.get("files")
        if not isinstance(files, list):
            raise ValueError(f"invalid committed export candidate file list: {c_root}")
        fnames: set[str] = set()
        for rec in files:
            _verify_batch_file(rec, c_root, fnames, is_root=False)
        occupied.add(folded)
        folders.add(folder)
    return folders


def _published_export_folder_names(folder_root: Path) -> set[str]:
    if not folder_root.exists() or not folder_root.is_dir() or folder_root.is_symlink():
        return set()
    reserved: set[str] = set()
    for entry in folder_root.iterdir():
        if entry.name.startswith(_EXPORT_BATCH_PREFIX) and entry.name.endswith(_EXPORT_BATCH_READY_SUFFIX):
            reserved.update(_ready_export_batch_folders(entry))
        else:
            reserved.add(entry.name)
    return reserved


def _export_failure_report_payloads(
    method: int, requested_count: int, successful_count: int, failures: tuple[ExportCandidateFailure, ...],
) -> tuple[tuple[str, bytes], ...]:
    cancelled = sum(f.error_type == "ExportCancelledError" for f in failures)
    unresolved = sum(f.error_type == "UnresolvedModeIdentityError" for f in failures)
    status = (
        "success" if not failures
        else "cancelled_partial_success" if (cancelled and successful_count)
        else "cancelled" if cancelled
        else "partial_success" if successful_count
        else "no_eligible_candidates"
    )
    payload = {
        "schema": "isodistort.export-candidate-status.v1",
        "method": int(method),
        "requested_candidate_count": int(requested_count),
        "successful_candidate_count": int(successful_count),
        "ineligible_candidate_count": len(failures),
        "unresolved_identity_candidate_count": unresolved,
        "cancelled_candidate_count": cancelled,
        "status": status,
        "failures": [asdict(f) for f in failures],
    }
    machine = (json.dumps(payload, ensure_ascii=False, sort_keys=True, indent=2) + "\n").encode("utf-8")
    lines = [
        f"Method {int(method)} export candidate status",
        f"requested={int(requested_count)} successful={int(successful_count)} ineligible={len(failures)}",
        "",
    ]
    for f in failures:
        lines.extend((
            f"#{f.position} candidate_index={f.candidate_index} {f.k_point_label}{f.k_coordinates}/{f.k_parameters}/{f.irrep_label}/{f.opd_symbol}/SG{f.space_group_number}",
            f"  {f.error_type}: {f.message}",
        ))
    return (
        ("export_candidate_status.json", machine),
        ("export_candidate_status.txt", ("\n".join(lines).rstrip() + "\n").encode("utf-8")),
    )


def render_export_batch(
    method: int, specs: list[SubgroupExportSpec], formats: list[str],
    failure_factory: Callable[[int, SubgroupInfo, Exception], ExportCandidateFailure],
) -> list[tuple[SubgroupExportSpec, tuple[tuple[str, bytes], ...]]]:
    rendered, failures = [], []
    for pos, spec in enumerate(specs, start=1):
        try:
            rendered.append((spec, render_subgroup_files(spec, formats)))
        except Exception as exc:  # noqa: BLE001
            failures.append(failure_factory(pos, spec.subgroup, exc))
    if failures:
        raise ExportPreparationError(method, failures)
    return rendered


def publish_export_batch(
    method: int, folder_root: Path,
    rendered_batch: list[tuple[SubgroupExportSpec, tuple[tuple[str, bytes], ...]]],
    failure_factory: Callable[[int, SubgroupInfo, Exception], ExportCandidateFailure],
    root_payloads: tuple[tuple[str, bytes], ...] = (),
) -> list[Path]:
    parent = folder_root.parent
    parent_existed = parent.exists()
    parent.mkdir(parents=True, exist_ok=True)
    root_is_dir = folder_root.exists() and folder_root.is_dir() and not folder_root.is_symlink()
    root_empty = root_is_dir and not any(folder_root.iterdir())
    staging = Path(tempfile.mkdtemp(prefix=".isodistort-batch-", dir=(folder_root if root_is_dir and not root_empty else parent)))
    active: tuple[int, SubgroupExportSpec] | None = None
    published_root = folder_root
    publish_guard = None

    def _all_failures(exc: Exception) -> ExportPreparationError:
        return ExportPreparationError(method, [failure_factory(pos, sp.subgroup, exc) for pos, (sp, _) in enumerate(rendered_batch, start=1)])

    try:
        folders: list[str] = []
        folders_cf: set[str] = set()
        for pos, (spec, payloads) in enumerate(rendered_batch, start=1):
            active = (pos, spec)
            folder = str(spec.folder_name or subgroup_label(spec.subgroup))
            if not folder or Path(folder).name != folder:
                raise ValueError(f"unsafe candidate export folder component: {folder!r}")
            if folder.casefold() in folders_cf:
                raise ValueError(f"duplicate candidate export folder: {folder!r}")
            folders.append(folder)
            folders_cf.add(folder.casefold())
            staged_folder = staging / folder
            staged_folder.mkdir()
            for fname, payload in payloads:
                name = str(fname)
                if not name or Path(name).name != name:
                    raise ValueError(f"unsafe export filename component: {name!r}")
                (staged_folder / name).write_bytes(bytes(payload))

        root_names: list[str] = []
        root_cf: set[str] = set()
        for fname, payload in root_payloads:
            name = str(fname)
            cf = name.casefold()
            if not name or Path(name).name != name or cf == _EXPORT_BATCH_MANIFEST.casefold() or cf in folders_cf or cf in root_cf:
                raise ValueError(f"unsafe or duplicate export root filename: {name!r}")
            root_names.append(name)
            root_cf.add(cf)
            (staging / name).write_bytes(bytes(payload))

        guard = _export_publish_lock(folder_root)
        guard.__enter__()
        publish_guard = guard
        if folder_root.exists() or folder_root.is_symlink():
            if not folder_root.is_dir() or folder_root.is_symlink():
                pos0, sp0 = active or (1, rendered_batch[0][0])
                raise ExportPreparationError(method, [failure_factory(pos0, sp0.subgroup, FileExistsError(f"export root is not a directory: {folder_root}"))])
            if not any(folder_root.iterdir()):
                folder_root.rmdir()
                try:
                    staging.rename(folder_root)
                except Exception as exc:
                    folder_root.mkdir(exist_ok=True)
                    raise _all_failures(exc) from exc
            else:
                reserved = {n.casefold() for n in _published_export_folder_names(folder_root)}
                conflicts = [
                    failure_factory(pos, sp.subgroup, FileExistsError(f"target candidate directory exists in a committed batch: {folder_root / f}"))
                    for pos, ((sp, _), f) in enumerate(zip(rendered_batch, folders, strict=True), start=1)
                    if f.casefold() in reserved
                ]
                if conflicts:
                    raise ExportPreparationError(method, conflicts)
                manifest = _export_batch_manifest(method, rendered_batch, folders, root_payloads)
                (staging / _EXPORT_BATCH_MANIFEST).write_bytes(manifest)
                published_root = folder_root / _ready_export_batch_name(manifest)
                if published_root.exists() or published_root.is_symlink():
                    raise _all_failures(FileExistsError(f"committed export batch exists: {published_root}"))
                try:
                    staging.rename(published_root)
                except Exception as exc:
                    raise _all_failures(exc) from exc
        else:
            try:
                staging.rename(folder_root)
            except Exception as exc:
                raise _all_failures(exc) from exc

        return [
            published_root / folder / fname
            for (_, payloads), folder in zip(rendered_batch, folders, strict=True)
            for fname, _ in payloads
        ] + [published_root / n for n in root_names]
    except ExportPreparationError:
        raise
    except Exception as exc:
        if active is None:
            raise
        raise ExportPreparationError(method, [failure_factory(active[0], active[1].subgroup, exc)]) from exc
    finally:
        if publish_guard is not None:
            publish_guard.__exit__(None, None, None)
        if staging.exists():
            shutil.rmtree(staging, ignore_errors=True)
        if not parent_existed and parent.exists():
            try:
                parent.rmdir()
            except OSError:
                pass
