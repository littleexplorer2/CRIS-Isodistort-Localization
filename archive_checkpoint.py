"""Create and verify local SHA-256 checkpoints without reading or publishing tool credentials."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from capture import ARCHIVE, EXPERIMENTS, HISTORICAL_ARCHIVE, ROOT, STAGING, digest, name_component, now

AREAS = (STAGING, "experiment_data", "webpage_info", HISTORICAL_ARCHIVE, ARCHIVE, EXPERIMENTS)


def regular_file(root: Path, path: Path) -> tuple[str, list]:
    if path.is_symlink() or not path.is_file() or path.resolve(strict=True) != path:
        raise ValueError(f"Indirect file in archive: {path}")
    before = path.stat()
    value = digest(path)
    after = path.stat()
    if (before.st_size, before.st_mtime_ns, before.st_ino) != (after.st_size, after.st_mtime_ns, after.st_ino):
        raise ValueError(f"Archive changed during read: {path}")
    return path.relative_to(root).as_posix(), [after.st_size, value]


def inventory(root: Path) -> dict:
    def fail(error):
        raise error

    def files():
        for name in AREAS:
            area = root / name
            if not os.path.lexists(area):
                continue
            if not area.is_dir() or area.resolve(strict=True) != area:
                raise ValueError(f"Indirect archive: {area}")
            for folder, dirs, names in os.walk(area, onerror=fail):
                here = Path(folder)
                for entry in dirs:
                    child = here / entry
                    if child.is_symlink() or child.resolve(strict=True) != child:
                        raise ValueError(f"Indirect directory in archive: {child}")
                for entry in names:
                    yield here / entry
    with ThreadPoolExecutor(max_workers=6) as pool:
        return dict(pool.map(lambda path: regular_file(root, path), files()))


def totals(files):
    return {area: {"files": len(items), "bytes": sum(s for s, _ in items)}
            for area in AREAS if (items := [v for k, v in files.items() if k.startswith(area + "/")])}


def location(root, name):
    path = root / ".archive_checkpoints" / (name_component(name) + ".json")
    if path.resolve() != path:
        raise ValueError("Checkpoint folder or file is indirect")
    return path


def save(root, name, files):
    if not files or any(key.split("/")[0] not in AREAS for key in files):
        raise ValueError("Checkpoint requires archive files only")
    path = location(root, name)
    path.parent.mkdir(exist_ok=True)
    stamp = path.with_suffix(".sha256")
    if os.path.lexists(stamp):
        raise FileExistsError(stamp)
    value = {"schema": 1, "created": now(), "totals": totals(files), "files": files}
    with path.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(value, f, sort_keys=True, ensure_ascii=False, indent=1)
        f.write("\n")
    fingerprint = digest(path)
    with stamp.open("x", encoding="ascii", newline="\n") as f:
        f.write(fingerprint + "\n")
    return {"checkpoint": name, "sha256": fingerprint, "files": len(files), "areas": value["totals"]}


def compare(root, name, files, expected=None):
    path = location(root, name)
    stamp = path.with_suffix(".sha256")
    if stamp.resolve(strict=True) != stamp:
        raise ValueError("Indirect checkpoint digest")
    raw = path.read_bytes()
    actual = hashlib.sha256(raw).hexdigest()
    if actual != stamp.read_text("ascii").strip() or (expected is not None and actual != expected):
        raise ValueError("Checkpoint SHA-256 mismatch")
    data = json.loads(raw.decode("utf-8"))
    baseline = data["files"]
    if data["schema"] != 1 or not baseline or totals(baseline) != data["totals"]:
        raise ValueError("Invalid checkpoint")
    return {"checkpoint": name, "sha256": actual, "files": len(files), "areas": totals(files),
            "missing": sorted(baseline.keys() - files.keys()), "added": sorted(files.keys() - baseline.keys()),
            "changed": sorted(k for k in baseline.keys() & files.keys() if baseline[k] != files[k])}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("create", "verify"))
    parser.add_argument("name")
    parser.add_argument("--sha256", help="Independent digest of the local checkpoint")
    args = parser.parse_args()
    location(ROOT, args.name)
    if args.operation == "create":
        if args.sha256:
            parser.error("--sha256 requires verify")
        result = save(ROOT, args.name, inventory(ROOT))
    else:
        result = compare(ROOT, args.name, inventory(ROOT), args.sha256)
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return int(any(result.get(key) for key in ("added", "changed", "missing")))


if __name__ == "__main__":
    raise SystemExit(main())
