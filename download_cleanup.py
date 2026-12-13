"""Retire receipt-backed originals when a Method 2 k point is closed."""

from contextlib import ExitStack
from hashlib import file_digest, sha256
import os
from pathlib import Path
from stat import S_ISREG

from capture import (
    RESULT_FILES, check_transfer_receipt, digest, download_identity, download_inbox,
    local_file, name_component, now, read_object,
)


def official_origin_digest(path: Path) -> str | None:
    """Additional, independent origin check for a separately reviewed Windows download."""
    try:
        raw = Path(str(path) + ":Zone.Identifier").read_bytes()
    except FileNotFoundError:
        return None
    return _origin_digest(raw)


def _origin_digest(raw: bytes) -> str | None:
    lines = raw.rstrip(b"\0\r\n").splitlines()
    expected = b"https://landau3.byu.edu/isodistortform.php"
    for key in (b"HostUrl=", b"ReferrerUrl="):
        if [line[len(key):] for line in lines if line.startswith(key)] != [expected]:
            return None
    return sha256(raw).hexdigest()


def matches_original(stat, entry: dict) -> bool:
    return (S_ISREG(stat.st_mode) and stat.st_size == entry["bytes"]
            and download_identity(stat) == entry.get("source_identity"))


def checked_original(path: Path, entry: dict) -> bool:
    stat = path.lstat()
    return (matches_original(stat, entry) and path.resolve() == path
            and ("source_zone_sha256" not in entry or (
                stat.st_nlink == 1 and bool(entry["source_zone_sha256"])
                and official_origin_digest(path) == entry["source_zone_sha256"]))
            and digest(path) == entry["sha256"] and download_identity(path.lstat()) == download_identity(stat))


def _open_windows_stream(path: Path, *, delete_access: bool):
    """Pin the staged file against writes, renames and deletion during the final check."""
    import ctypes
    from ctypes import wintypes as win
    import msvcrt

    kernel = ctypes.WinDLL("kernel32", use_last_error=True)
    open_file = kernel.CreateFileW
    open_file.argtypes = (win.LPCWSTR, win.DWORD, win.DWORD, win.LPVOID, win.DWORD, win.DWORD, win.HANDLE)
    open_file.restype = win.HANDLE
    read, delete, share_read, share_delete = 0x80000000, 0x10000, 1, 4
    open_existing, open_reparse_point = 3, 0x00200000
    # The alternate stream needs to share our DELETE access to the primary stream.
    handle = open_file(str(path), read | (delete if delete_access else 0),
                       share_read if delete_access else share_read | share_delete,
                       None, open_existing, open_reparse_point, None)
    if handle == win.HANDLE(-1).value:
        raise ctypes.WinError(ctypes.get_last_error())
    try:
        fd = msvcrt.open_osfhandle(handle, os.O_RDONLY | os.O_BINARY | os.O_NOINHERIT)
    except BaseException:
        kernel.CloseHandle(win.HANDLE(handle))
        raise
    return os.fdopen(fd, "rb")


def _mark_windows_delete(fd: int) -> None:
    import ctypes
    from ctypes import wintypes as win
    import msvcrt

    set_info = ctypes.WinDLL("kernel32", use_last_error=True).SetFileInformationByHandle
    set_info.argtypes = (win.HANDLE, ctypes.c_int, win.LPVOID, win.DWORD)
    set_info.restype = win.BOOL
    disposition = win.BOOLEAN(1)
    file_disposition_info = 4
    if not set_info(msvcrt.get_osfhandle(fd), file_disposition_info,
                    ctypes.byref(disposition), ctypes.sizeof(disposition)):
        raise ctypes.WinError(ctypes.get_last_error())


def _delete_verified(path: Path, entry: dict) -> bool:
    if os.name != "nt":
        if not checked_original(path, entry):
            return False
        path.unlink()
        return True

    # Do not reopen the path between verifying the bytes and setting FileDispositionInfo.
    with _open_windows_stream(path, delete_access=True) as stream, ExitStack() as pins:
        fd = stream.fileno()
        info = os.fstat(fd)
        if not matches_original(info, entry) or info.st_nlink != 1 or path.resolve() != path:
            return False
        if file_digest(stream, "sha256").hexdigest() != entry["sha256"]:
            return False
        if "source_zone_sha256" in entry:
            try:
                # NTFS share flags for writing apply to each named stream separately.
                zone = pins.enter_context(_open_windows_stream(Path(str(path) + ":Zone.Identifier"),
                                                              delete_access=False))
            except FileNotFoundError:
                return False
            if (not entry["source_zone_sha256"] or not os.path.samestat(info, os.fstat(zone.fileno()))
                    or _origin_digest(zone.read()) != entry["source_zone_sha256"]):
                return False
        final = os.fstat(fd)
        if not matches_original(final, entry) or final.st_nlink != 1:
            return False
        _mark_windows_delete(fd)
    return True


def retire_original(source: Path, quarantined: Path, entry: dict) -> str:
    try:
        staged = quarantined.lstat()
    except FileNotFoundError:
        staged = None
    if staged is None:
        try:
            matches = checked_original(source, entry)
        except FileNotFoundError:
            return "already_absent"
        if not matches:
            return "retained_changed_or_unverified"
        # Windows rename never replaces an existing path. Keeping both names in
        # the same directory makes the recovery independent of the archive volume.
        source.rename(quarantined)
    if not checked_original(quarantined, entry):
        if staged is not None:
            return "retained_in_quarantine"
        try:
            quarantined.rename(source)
        except FileExistsError:
            return "retained_in_quarantine"
        return "retained_changed_or_unverified"
    return "removed" if _delete_verified(quarantined, entry) else "retained_in_quarantine"


def cleanup_downloads(root: Path, inbox: Path, verified_receipts: list[tuple[Path, dict]]) -> dict:
    """Recheck the transfer copies and touch only originals linked to a verified archive."""
    inbox = download_inbox(inbox, root)
    outputs = {filename: role for role, filename in RESULT_FILES.items() if role != "details"}
    entries = {}
    retained = []
    other_inboxes = 0
    for run, verified in verified_receipts:
        for relative, expected in verified.get("transfer_receipts_sha256", {}).items():
            receipt = local_file(run, relative)
            if digest(receipt) != expected:
                raise ValueError("The transfer receipt changed before download cleanup")
            record = read_object(receipt)
            source = Path(record["source"])
            if record.get("transfer") != "verified_copy":
                continue
            if source.parent != inbox:
                other_inboxes += 1
                continue
            role = record["save_as"]
            staged = Path(record["destination"])
            if (role not in outputs or role != staged.name or not staged.is_relative_to(run)
                    or record["sha256"] != verified["sha256"].get(role)):
                raise ValueError("Download cleanup does not match the archived export")
            local = local_file(run, staged.relative_to(run).as_posix())
            if (check_transfer_receipt(run, local, digest(local), "official") != receipt
                    or source.name != record["browser_name"]):
                raise ValueError("Download cleanup has no matching original transfer")
            stem = local.parent.name.partition("-")[0]
            prior_equivalence = run / "snapshots-iab" / f"{stem}-{outputs[role]}-equivalent-downloads.json"
            unproven_main = record.get("retain_original") or (
                prior_equivalence.is_file() and "download_event_path" not in record.get("browser_file", {})
            )
            for name in [*record.get("retained_equivalents", ()), *([source.name] if unproven_main else [])]:
                retained.append({"name": name_component(name), "sha256": record["sha256"],
                                 "state": "retained_unverified"})
            for entry in (record, *record.get("equivalent_sources", ())):
                if entry is record and unproven_main:
                    continue
                original = Path(entry["source"])
                if original.parent != inbox or (entry["sha256"], entry["bytes"]) != (record["sha256"], record["bytes"]):
                    raise ValueError("An equivalent browser download falls outside its verified transfer")
                name_component(original.name)
                key = sha256(f"{expected}\n{original.name}".encode("utf-8")).hexdigest()
                entries[(original, key)] = entry

    results = retained
    for (source, key), entry in entries.items():
        quarantined = inbox / f".isodistort-cleanup-{key}.pending"
        result = {"name": source.name, "sha256": entry["sha256"], "transfer_key": key}
        try:
            result["state"] = retire_original(source, quarantined, entry)
        except OSError as error:
            result.update(state="retry_local_io", error=str(error))
        if result["state"] == "retained_in_quarantine":
            result["retained_name"] = quarantined.name
        results.append(result)
    return {"at": now(), "inbox": str(inbox), "other_inbox_originals": other_inboxes, "files": results}
