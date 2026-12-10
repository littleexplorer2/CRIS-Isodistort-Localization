"""Read-only CIF pairing for the integrated validation suite.

Official reference CIFs go in ``compare/true/``. Local files to check go in
``compare/item/``. Pairing is by relative path under those two folders.
Paths come from ``tests/validation/config/settings.yaml``.
"""

from __future__ import annotations

import sys
from pathlib import Path

from ..config import get_config

_cfg = get_config()
VALIDATE_ROOT = _cfg.project_root
COMPARE_ROOT = _cfg.compare_root
ITEM_DIR = _cfg.item_dir
TRUE_DIR = _cfg.true_dir
DEFAULT_PATTERN = _cfg.pattern


def experiment_data_dir() -> Path:
    """Original crystal inputs in the external download workspace."""
    return _cfg.download_workspace / "experiment_data"


def webpage_archive_dir() -> Path:
    """Read-only official browser pages, for validation only."""
    return _cfg.download_workspace / "webpage_info"


def historical_archive_dir() -> Path:
    """Prior official exports retained for explicit historical comparisons."""
    return _cfg.download_workspace / "output_compare"


def official_output_dir() -> Path:
    """New official exports, read only by the comparison suite."""
    return _cfg.download_workspace / "official_output"


def validation_output_path(path: Path) -> Path:
    """Prevent local validation products from landing in the reference workspace."""
    resolved = path.expanduser().resolve()
    if resolved.is_relative_to(_cfg.download_workspace.resolve()):
        raise ValueError(f"Validation output must stay outside the download workspace: {resolved}")
    return resolved


def saved_web_exports_dir() -> Path:
    """Local downloads explicitly saved for comparison."""
    return _cfg.saved_web_exports


def input_record_path(path: Path, workspace: Path) -> str:
    """Keep the logical labels used when independent input bytes are signed."""
    originals = experiment_data_dir()
    base = originals.parent if path.is_relative_to(originals) else workspace
    return path.relative_to(base).as_posix()


def resolve_input_record(value: str, workspace: Path) -> Path:
    """Resolve a recorded input without admitting official result files."""
    path = Path(value)
    originals = experiment_data_dir().resolve()
    if path.parts[:1] == (originals.name,):
        path = originals.joinpath(*path.parts[1:]).resolve()
        if not path.is_relative_to(originals):
            raise ValueError(f"Input path escapes experiment_data: {value}")
    else:
        path = (workspace / path).resolve()
    if path.is_relative_to(originals.parent) and not path.is_relative_to(originals):
        raise ValueError(f"Only experiment_data in the download workspace can provide calculation inputs: {value}")
    if not (path.is_relative_to(originals) or path.is_relative_to(workspace.resolve())):
        raise ValueError(f"Independent inputs must be recorded in experiment_data or CRIS: {value}")
    if path in {(originals / name).resolve() for name in _cfg.legacy_reference_cifs}:
        raise ValueError(f"Historical official reference cannot be a calculation input: {value}")
    return path


BATCH_PAIRING_HINT = (
    "批量比较按相对路径配对：compare/true/ 与 compare/item/ 中对应文件的相对路径须一致。"
    "原始参考文件保持只读；如名称不同，请使用 compare --local / --reference 显式配对。"
)

def list_relative_cifs(root: Path, pattern: str | None = None) -> list[str]:
    if pattern is None:
        pattern = DEFAULT_PATTERN
    if not root.is_dir():
        return []
    return sorted(path.relative_to(root).as_posix() for path in root.rglob(pattern) if path.is_file())


def pairing_status(pattern: str | None = None) -> tuple[list[str], list[str], list[str]]:
    """Return ``(paired, item_only, true_only)`` relative CIF paths."""
    if pattern is None:
        pattern = DEFAULT_PATTERN
    item = set(list_relative_cifs(ITEM_DIR, pattern))
    true = set(list_relative_cifs(TRUE_DIR, pattern))
    return sorted(item & true), sorted(item - true), sorted(true - item)


def format_unpaired_warning(item_only: list[str], true_only: list[str]) -> str | None:
    """Describe unmatched paths without modifying reference files."""
    if not item_only and not true_only:
        return None
    lines = [
        "发现文件名对不上。批量比较按相对路径一一对应；请检查配对，不要修改参考原件。",
        "compare/true/ 与 compare/item/ 相对路径不同的文件，可用 compare --local / --reference 显式配对。",
    ]
    if item_only:
        lines.append("只在 compare/item/ 中：")
        lines.extend(f"  {name}" for name in item_only)
    if true_only:
        lines.append("只在 compare/true/ 中：")
        lines.extend(f"  {name}" for name in true_only)
    return "\n".join(lines)


def warn_unpaired_filenames(*, file=None, pattern: str | None = None) -> bool:
    """Print a pairing reminder as soon as unpaired CIF names are found.

    Returns True when a mismatch exists. ``file`` defaults to stderr so JSON
    reports on stdout stay intact.
    """
    _paired, item_only, true_only = pairing_status(pattern)
    text = format_unpaired_warning(item_only, true_only)
    if text is None:
        return False
    print(text, file=sys.stderr if file is None else file)
    return True


def resolve_pair(relative_path: str) -> tuple[Path, Path]:
    """Map a path relative to ``compare/item`` and ``compare/true``."""
    text = str(relative_path).strip().replace("\\", "/")
    if not text:
        raise ValueError("relative CIF path is empty")
    rel = Path(text)
    if rel.is_absolute() or ".." in rel.parts:
        raise ValueError(f"CIF path must be relative to compare/item and compare/true (got {relative_path!r})")
    return ITEM_DIR / rel, TRUE_DIR / rel
