"""Configuration loader for ``settings.yaml`` and ``ISODATA`` environment setup."""
import math
import os
import sys
from pathlib import Path

import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[2]
CONFIG_PATH = PROJECT_ROOT / "resources" / "config" / "settings.yaml"


def _is_source_checkout() -> bool:
    return (PROJECT_ROOT / "pyproject.toml").is_file() and (PROJECT_ROOT / "main_web.py").is_file()


def _user_runtime_root() -> Path:
    if sys.platform == "win32":
        local = Path(os.environ.get("LOCALAPPDATA", "").strip())
        return (local if local.is_absolute() else Path.home() / "AppData" / "Local") / "ISODISTORT"
    if sys.platform == "darwin":
        return Path.home() / "Library" / "Application Support" / "ISODISTORT"
    state = Path(os.environ.get("XDG_STATE_HOME", "").strip())
    return (state if state.is_absolute() else Path.home() / ".local" / "state") / "isodistort"


class Config:
    """Global configuration singleton loaded from ``settings.yaml``."""

    _instance = None
    _loaded = False

    def __new__(cls):
        if cls._instance is None:
            cls._instance = super().__new__(cls)
        return cls._instance

    def __init__(self):
        if self._loaded:
            return
        self._load_config()
        self._setup_environment()
        self._loaded = True

    def _load_config(self):
        with open(CONFIG_PATH, encoding="utf-8") as f:
            self._cfg = yaml.safe_load(f)

    def _setup_environment(self):
        os.environ["ISODATA"] = str(self.resolve_path(self._cfg["isobyu"]["data_dir"]))

    def resolve_path(self, rel_path: str) -> Path:
        p = Path(rel_path)
        return p if p.is_absolute() else (CONFIG_PATH.parent / rel_path).resolve()

    @property
    def runtime_root(self) -> Path:
        override = os.environ.get("ISODISTORT_RUNTIME_ROOT", "").strip()
        if override:
            root = Path(override).expanduser()
            if not root.is_absolute():
                raise ValueError("ISODISTORT_RUNTIME_ROOT must be an absolute path")
            return root.resolve()
        return PROJECT_ROOT.resolve() if _is_source_checkout() else _user_runtime_root().resolve()

    def resolve_runtime_path(self, rel_path: str) -> Path:
        configured = self.resolve_path(rel_path)
        if Path(rel_path).is_absolute() or (not os.environ.get("ISODISTORT_RUNTIME_ROOT", "").strip() and _is_source_checkout()):
            return configured
        try:
            relative = configured.relative_to(PROJECT_ROOT.resolve())
        except ValueError as exc:
            raise ValueError(
                f"Relative runtime path {rel_path!r} escapes the project root; "
                "use an absolute path for storage outside the runtime root"
            ) from exc
        return self.runtime_root / relative

    @property
    def iso_bin(self) -> Path:
        return self.resolve_path(self._cfg["isobyu"]["bin_dir"]) / self._cfg["isobyu"]["iso_bin"]

    @property
    def findsym_bin(self) -> Path:
        return self.resolve_path(self._cfg["isobyu"]["bin_dir"]) / self._cfg["isobyu"]["findsym_bin"]

    @property
    def temp_dir(self) -> Path:
        d = self.resolve_runtime_path(self._cfg["runtime"]["temp_dir"])
        d.mkdir(parents=True, exist_ok=True)
        return d

    @property
    def output_dir(self) -> Path:
        d = self.resolve_runtime_path(self._cfg["runtime"]["output_dir"])
        d.mkdir(parents=True, exist_ok=True)
        return d

    @property
    def timeout(self) -> int:
        return self._cfg["runtime"]["timeout"]

    @property
    def generation_timeout(self) -> int:
        return self._cfg["runtime"].get("generation_timeout", 3600)

    def _nonnegative_runtime_int(self, key: str, default: int = 0) -> int:
        value = self._cfg["runtime"].get(key, default)
        msg = f"Invalid configuration runtime.{key}={value!r}: expected a non-negative integer (0 = unlimited)"
        if isinstance(value, bool) or (isinstance(value, float) and not value.is_integer()):
            raise ValueError(msg)
        try:
            parsed = int(value)
        except (TypeError, ValueError) as exc:
            raise ValueError(msg) from exc
        if parsed < 0:
            raise ValueError(f"Invalid configuration runtime.{key}={parsed}: expected a non-negative integer (0 = unlimited)")
        return parsed

    @property
    def method3_max_parametric_values(self) -> int:
        return self._nonnegative_runtime_int("method3_max_parametric_values")

    @property
    def method3_max_backend_queries(self) -> int:
        return self._nonnegative_runtime_int("method3_max_backend_queries")

    @property
    def method3_max_quotient_order(self) -> int:
        value = self._nonnegative_runtime_int("method3_max_quotient_order")
        if value < 1:
            raise ValueError("Invalid configuration runtime.method3_max_quotient_order: expected a positive integer")
        return value

    @property
    def method3_max_coupled_states(self) -> int:
        return self._nonnegative_runtime_int("method3_max_coupled_states")

    @property
    def web_port(self) -> int:
        return int(self._cfg["runtime"].get("web_port", 8000))

    @property
    def web_idle_timeout(self) -> int:
        return int(self._cfg["runtime"].get("web_idle_timeout", 60))

    def _positive_default_float(self, key: str, fallback: str | None = None) -> float:
        defaults = self._cfg["defaults"]
        if key in defaults:
            raw = defaults[key]
        elif fallback is not None and fallback in defaults:
            raw = defaults[fallback]
        else:
            raise KeyError(f"missing defaults.{key}")
        msg = f"Invalid configuration defaults.{key}={raw!r}: expected a finite positive number"
        if isinstance(raw, bool):
            raise ValueError(msg)
        try:
            value = float(raw)
        except (TypeError, ValueError) as exc:
            raise ValueError(msg) from exc
        if not math.isfinite(value) or value <= 0.0:
            raise ValueError(msg)
        return value

    @property
    def symmetry_cartesian_tolerance_angstrom(self) -> float:
        return self._positive_default_float("symmetry_cartesian_tolerance_angstrom", "position_tolerance")

    @property
    def symmetry_angle_tolerance_degrees(self) -> float:
        return self._positive_default_float("symmetry_angle_tolerance_degrees")

    @property
    def affine_exact_cartesian_tolerance_angstrom(self) -> float:
        return self._positive_default_float("affine_exact_cartesian_tolerance_angstrom")

    @property
    def fractional_coordinate_tolerance(self) -> float:
        return self._positive_default_float("fractional_coordinate_tolerance")

    @property
    def position_tolerance(self) -> float:
        return self.symmetry_cartesian_tolerance_angstrom

    @property
    def lattice_tolerance(self) -> float:
        return self._positive_default_float("lattice_tolerance")

    @property
    def eps(self) -> float:
        return self.lattice_tolerance if "eps" not in self._cfg["defaults"] else self._positive_default_float("eps")

    @property
    def defaults(self) -> dict:
        return self._cfg["defaults"]


def get_config() -> Config:
    return Config()
