"""iso（Isotropy 9.6.1）封装：k 点枚举、不可约表示、各向同性子群、畴、模式基矢。"""

from __future__ import annotations

import hashlib
import json
import os
import queue
import re
import shlex
import subprocess
import threading
import time
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field, replace
from fractions import Fraction
from math import gcd, isfinite, lcm

import numpy as np

from backend.models.iso_mode_models import (
    InvariantDirection,
    MacroscopicTensorBasis,
    MacroscopicTensorBlock,
    MicroscopicColumnProvenance,
    MicroscopicVectorBlock,
    MicroscopicVectorRow,
    ModeIdentity,
    ModeIdentityFailure,
    ModeIdentityStatus,
    SymbolicTensorComponent,
    microscopic_float_column_digest,
    validate_microscopic_mode_source,
)
from backend.tables.kpoints_official import iso_star_coordinates, official_special_k_coords
from backend.utils import (
    MissingSubgroupDatabaseError,
    OutputParseError,
    WrapperRunError,
    WrapperTimeoutError,
    detect_blocked_generation,
    detect_missing_subgroup_db,
    get_config,
    parse_bush_table,
    parse_coords_token,
    parse_domain_table,
    parse_irrep_table,
    parse_kpoint_table,
    parse_subgroup_table,
)
from backend.utils.lattice import (
    as_fraction,
    centering_primitive_matrix,
    multiply,
    rational_column_space_projector,
)
from backend.utils.opd_format import (
    direction_coefficient_matrix,
    format_k_active,
    format_opd_line,
    format_opd_line_body,
    official_method1_fields,
    resolve_active_k_star_coordinates,
)
from backend.utils.schoenflies import hm_symbol
from backend.utils.text_parser import (
    k_coordinate_parameters,
    parse_invariant_direction_table,
    parse_macroscopic_tensor_blocks,
    parse_microscopic_vector_blocks,
)

from .base_wrapper import BaseWrapper, _decode_process_output

_ISO_SENTINEL = "Current setting is International"
_SENTINEL_BYTES = _ISO_SENTINEL.encode("ascii")


class _IsoInteractiveWorker:
    """Persistent interactive ``iso`` process reusing loaded ISODATA tables."""

    def __init__(self, *, mode: str, binary: str, isodata: str, stage_dir: str, timeout: float) -> None:
        self.isodata, self.stage_dir, self._closed = isodata, stage_dir, False
        env = os.environ.copy()
        if mode == "wsl":
            env["WSL_UTF8"] = "1"
            cmd = f"export ISODATA={shlex.quote(isodata)} && cd {shlex.quote(stage_dir)} && exec {shlex.quote(binary)}"
            argv, cwd = ["wsl.exe", "-e", "sh", "-c", cmd], None
        else:
            env["ISODATA"] = isodata
            argv, cwd = [binary], stage_dir
        self._proc = subprocess.Popen(argv, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=env, cwd=cwd, bufsize=0)  # noqa: S603,S607
        self._queue: queue.Queue[bytes | None] = queue.Queue()
        threading.Thread(target=self._read_loop, daemon=True).start()
        assert self._proc.stdin is not None
        self._proc.stdin.write(b"PAGE NOBREAK\nSCREEN 200\nDISPLAY SETTING\n")
        self._proc.stdin.flush()
        self._read_until_sentinel(2, timeout=timeout)

    def _read_loop(self) -> None:
        assert self._proc.stdout is not None
        try:
            while line := self._proc.stdout.readline():
                self._queue.put(line)
        finally:
            self._queue.put(None)

    def alive(self) -> bool:
        return not self._closed and self._proc.poll() is None

    def _read_until_sentinel(self, target_hits: int, *, timeout: float) -> str:
        deadline, chunks, hits = time.monotonic() + float(timeout), [], 0
        while True:
            rem = deadline - time.monotonic()
            if rem <= 0:
                self.kill()
                raise subprocess.TimeoutExpired(["iso"], timeout)
            try:
                line = self._queue.get(timeout=rem)
            except queue.Empty as exc:
                self.kill()
                raise subprocess.TimeoutExpired(["iso"], timeout) from exc
            if line is None:
                self.kill()
                raise WrapperRunError("iso", self._proc.returncode or 1, _decode_process_output(b"".join(chunks), diagnostic=True) or "iso process terminated unexpectedly")
            if _SENTINEL_BYTES in line:
                hits += 1
                if hits >= target_hits:
                    break
            chunks.append(line)
        return _decode_process_output(b"".join(chunks), diagnostic=False)

    def run(self, commands: str, *, timeout: float) -> str:
        if not self.alive():
            raise WrapperRunError("iso", 1, "Persistent iso worker is not running")
        body = commands.rstrip("\n")
        inner = sum(1 for ln in body.splitlines() if ln.strip().upper() == "DISPLAY SETTING")
        trail = "\n" if commands.endswith("\n\n") else ""
        payload = f"CANCEL SHOW ALL\nCANCEL VALUE ALL\n{body}{trail}\nDISPLAY SETTING\n"
        assert self._proc.stdin is not None
        try:
            self._proc.stdin.write(payload.encode("utf-8"))
            self._proc.stdin.flush()
        except OSError as exc:
            self.kill()
            raise WrapperRunError("iso", 1, f"Persistent iso write failed: {exc}") from exc
        out = self._read_until_sentinel(inner + 1, timeout=timeout)
        return f"{_ISO_SENTINEL} (new ed.) with conventional basis vectors.\n{out}"

    def close(self) -> None:
        if self._closed:
            return
        self._closed = True
        try:
            if self._proc.poll() is None and self._proc.stdin is not None:
                self._proc.stdin.write(b"QUIT\n")
                self._proc.stdin.flush()
                self._proc.wait(timeout=1.5)
        except Exception:
            self.kill()

    def kill(self) -> None:
        self._closed = True
        try:
            if self._proc.poll() is None:
                self._proc.kill()
                self._proc.wait(timeout=1.0)
        except Exception:
            pass


@dataclass(frozen=True)
class _InvariantDirectionTransport:
    symbol: str
    domain_number: int
    direction_raw: str


@dataclass(frozen=True)
class _MicroscopicResolvedQuery:
    invariant: InvariantDirection
    direction_selector: str
    transport_direction: str
    transport_domain_number: int
    blocks: tuple[MicroscopicVectorBlock, ...]


@dataclass
class KPointInfo:
    label: str
    coordinates: list[str]
    parameters: list[str]
    is_special: bool
    kovalev: str | None = None
    star: tuple[tuple[str, ...], ...] = ()

    def __post_init__(self) -> None:
        self.parameters = k_coordinate_parameters(self.coordinates)
        self.is_special = not self.parameters


@dataclass
class IrrepInfo:
    label: str
    dimension: int
    active: bool = True


@dataclass
class SubgroupInfo:
    index: int
    space_group_number: int
    space_group_symbol: str = ""
    subgroup_index: int = 0
    size: int = 1
    is_maximal: bool = False
    opd_symbol: str = ""
    opd_vector: list[float] = field(default_factory=list)
    basis_vectors: list[list[float]] = field(default_factory=list)
    origin: list[float] = field(default_factory=lambda: [0.0, 0.0, 0.0])
    k_point_label: str = ""
    irrep_label: str = ""
    k_parameters: list[str] = field(default_factory=list)
    k_coordinates: list[str] = field(default_factory=list)
    parent_sg: int = 0
    opd_dir_raw: str = ""
    basis_raw: str = ""
    origin_raw: str = ""
    k_active_raw: str = ""
    method3_route_resolution: str = "known_single_ir"
    method3_embedding_id: str | None = None
    mode_identity_status: ModeIdentityStatus = "not_checked"
    mode_identity_failures: tuple[ModeIdentityFailure, ...] = ()
    ambiguous_iso_symbol: bool = False

    def describe(self) -> str:
        return f"#{self.index}: SG {self.space_group_number} {self.space_group_symbol} k={self.k_point_label} IR={self.irrep_label} OPD={self.opd_symbol}"

    def _opd_kwargs(self) -> dict:
        return {
            "irrep_label": self.irrep_label, "opd_symbol": self.opd_symbol, "opd_dir_raw": self.opd_dir_raw,
            "space_group_number": self.space_group_number, "space_group_symbol": self.space_group_symbol,
            "basis_raw": self.basis_raw, "origin_raw": self.origin_raw, "size": self.size,
            "subgroup_index": self.subgroup_index, "k_coordinates": self.k_coordinates,
            "parent_sg": self.parent_sg or None, "k_active_raw": self.k_active_raw or None,
            "basis_vectors": self.basis_vectors, "origin": self.origin,
        }

    def official_fields(self) -> dict[str, str | int]:
        return official_method1_fields(**self._opd_kwargs())

    def opd_line(self) -> str:
        return format_opd_line(**self._opd_kwargs())

    def opd_line_body(self, *, pad_opd: bool | None = None) -> str:
        return format_opd_line_body(**self._opd_kwargs(), pad_opd=(not bool(self.k_parameters)) if pad_opd is None else pad_opd)


@dataclass
class DomainInfo:
    domain_number: int
    generator: str = ""
    space_group_number: int = 0
    space_group_symbol: str = ""
    subgroup_index: int = 0
    opd_symbol: str = ""
    opd_dir_raw: str = ""
    opd_vector: list[float] = field(default_factory=list)
    basis_vectors: list[list[float]] = field(default_factory=list)
    origin: list[float] = field(default_factory=lambda: [0.0, 0.0, 0.0])


@dataclass
class BushMode:
    irrep_label: str
    opd_symbol: str
    wyckoff_letter: str
    point: list[float]
    point_raw: list[str] = field(default_factory=list)
    displacements: list[list[float]] = field(default_factory=list)


@dataclass(frozen=True)
class MicroscopicDomainExtensionEvidence:
    schema_version: str
    relation_status: str
    comparison_domain_kind: str
    comparison_point_count: int
    full_point_count: int
    mode_count: int
    reference_rank: int
    canonical_output_column_index: int
    comparison_point_digest: str
    full_point_digest: str
    transport_digest: str
    reference_basis_digest: str
    canonical_source_basis_digest: str
    canonical_source_column_token: str
    canonical_source_order_key: tuple[int, int, int]
    change_of_basis_digest: str
    extended_basis_digest: str
    extended_column_digest: str
    coefficient_column: tuple[float, ...]
    reference_condition_number: float
    canonical_condition_number: float
    change_of_basis_condition_number: float
    rank_relative_tolerance: float
    cartesian_absolute_tolerance_angstrom: float
    maximum_condition_number: float
    maximum_cartesian_residual_angstrom: float
    residual_tolerance_angstrom: float
    maximum_normalized_residual: float
    residual_norm: str
    matrix_convention: str

    def __post_init__(self) -> None:
        if self.schema_version != "bush-domain-extension-v1":
            raise ValueError("unknown microscopic domain-extension schema")
        if self.relation_status != "verified_bush_domain_extension":
            raise ValueError("unknown microscopic domain-extension relation")
        if self.comparison_domain_kind not in {"exact_common_points", "phase_proven_transported_points"}:
            raise ValueError("unknown microscopic domain-extension comparison domain")
        if (self.comparison_point_count <= 0 or self.full_point_count < self.comparison_point_count or self.mode_count <= 0
                or self.reference_rank != self.mode_count or not (0 <= self.canonical_output_column_index < self.mode_count)
                or len(self.coefficient_column) != self.mode_count):
            raise ValueError("microscopic domain-extension dimensions are inconsistent")
        if len(self.canonical_source_order_key) != 3 or any(v < 0 for v in self.canonical_source_order_key):
            raise ValueError("microscopic domain extension has an invalid source index")
        digests = (self.comparison_point_digest, self.full_point_digest, self.transport_digest, self.reference_basis_digest,
                   self.canonical_source_basis_digest, self.change_of_basis_digest, self.extended_basis_digest, self.extended_column_digest)
        if any(re.fullmatch(r"[0-9a-f]{64}", v) is None for v in digests):
            raise ValueError("microscopic domain-extension digest is invalid")
        if not self.canonical_source_column_token.strip():
            raise ValueError("microscopic domain extension lacks a source column token")
        numeric = (*self.coefficient_column, self.reference_condition_number, self.canonical_condition_number,
                   self.change_of_basis_condition_number, self.rank_relative_tolerance, self.cartesian_absolute_tolerance_angstrom,
                   self.maximum_condition_number, self.maximum_cartesian_residual_angstrom, self.residual_tolerance_angstrom, self.maximum_normalized_residual)
        if any(not isfinite(v) for v in numeric):
            raise ValueError("microscopic domain-extension evidence must be finite")
        if (min(self.reference_condition_number, self.canonical_condition_number, self.change_of_basis_condition_number, self.maximum_condition_number) < 1.0
                or max(self.reference_condition_number, self.canonical_condition_number, self.change_of_basis_condition_number) > self.maximum_condition_number
                or self.rank_relative_tolerance <= 0.0 or self.cartesian_absolute_tolerance_angstrom <= 0.0 or self.residual_tolerance_angstrom <= 0.0
                or self.maximum_cartesian_residual_angstrom < 0.0 or self.maximum_cartesian_residual_angstrom > self.residual_tolerance_angstrom
                or not (0.0 <= self.maximum_normalized_residual <= 1.0)):
            raise ValueError("microscopic domain-extension numerical proof is invalid")
        if self.residual_norm != "cartesian_frobenius_angstrom":
            raise ValueError("unknown microscopic domain-extension residual norm")
        if self.matrix_convention != "R_common@T=C_common;C_full=R_full@T":
            raise ValueError("unknown microscopic domain-extension matrix convention")


@dataclass
class DistortionMode:
    irrep_label: str
    dimension: int = 1
    mode_type: str = "displacive"
    basis_vectors: list[list[float]] = field(default_factory=list)
    wyckoff_site: str = ""
    k_point_label: str = ""
    opd_symbol: str = ""
    opd_dir_raw: str = ""
    bush_modes: list[BushMode] = field(default_factory=list)
    amplitude_key: str = ""
    site_irrep: str = ""
    k_coords_label: str = ""
    opd_component: str = "a"
    wyckoff_orbit_id: str = ""
    mode_identity: ModeIdentity | None = None
    microscopic_provenance: MicroscopicColumnProvenance | None = None
    microscopic_domain_extension: MicroscopicDomainExtensionEvidence | None = None


def microscopic_subgroup_embedding_tokens(subgroup: SubgroupInfo) -> tuple[tuple[tuple[str, ...], ...], tuple[str, ...]]:
    raw_vecs = re.findall(r"\(([^()]*)\)", str(subgroup.basis_raw or ""))
    bvals: Sequence[Sequence[object]] = tuple(tuple(t.strip() for t in v.split(",")) for v in raw_vecs) if len(raw_vecs) == 3 else tuple(tuple(r) for r in (subgroup.basis_vectors or ()))
    if len(bvals) != 3 or any(len(r) != 3 for r in bvals):
        raise ValueError("child embedding requires a 3x3 basis")
    basis = tuple(tuple(str(as_fraction(v)) for v in r) for r in bvals)
    raw_orig = str(subgroup.origin_raw or "").strip()
    ovals: Sequence[object] = tuple(t.strip() for t in raw_orig[1:-1].split(",")) if raw_orig.startswith("(") and raw_orig.endswith(")") else tuple(subgroup.origin or ())
    if len(ovals) != 3:
        raise ValueError("child embedding requires a three-component origin")
    return basis, tuple(str(as_fraction(v)) for v in ovals)


def microscopic_subgroup_translation_lattice(subgroup: SubgroupInfo) -> tuple[tuple[str, ...], ...]:
    basis, _ = microscopic_subgroup_embedding_tokens(subgroup)
    sym = (str(subgroup.space_group_symbol or "") or hm_symbol(int(subgroup.space_group_number or 1))).replace(" ", "")
    centering = next((c.upper() for c in sym if c.upper() in "PABCIFR"), "P")
    prim = multiply(centering_primitive_matrix(centering), tuple(tuple(as_fraction(v) for v in r) for r in basis))
    return tuple(tuple(str(v) for v in r) for r in prim)


def microscopic_extension_digest(payload: object) -> str:
    def _stable(v: object) -> object:
        if isinstance(v, Fraction):
            return {"fraction": [v.numerator, v.denominator]}
        if isinstance(v, float):
            if not isfinite(v):
                raise ValueError("extension digest cannot contain a non-finite float")
            return {"float_hex": v.hex()}
        if isinstance(v, Mapping):
            return {str(k): _stable(val) for k, val in sorted(v.items(), key=lambda p: str(p[0]))}
        if isinstance(v, (list, tuple)):
            return [_stable(item) for item in v]
        if isinstance(v, (str, int, bool)) or v is None:
            return v
        raise TypeError(f"unsupported extension digest value {type(v).__name__}")

    return hashlib.sha256(json.dumps(_stable(payload), sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("utf-8")).hexdigest()


def microscopic_bush_column_digest(bush_modes: Sequence[BushMode]) -> str:
    return microscopic_extension_digest([
        {"irrep": b.irrep_label, "opd": b.opd_symbol, "wyckoff": b.wyckoff_letter,
         "point_raw": tuple(str(v) for v in b.point_raw), "displacements": tuple(tuple(float(v) for v in vec) for vec in b.displacements)}
        for b in bush_modes
    ])


def microscopic_bush_row_digest(bush_modes: Sequence[BushMode]) -> str:
    return microscopic_extension_digest([[str(v) for v in b.point_raw] for b in bush_modes])


def microscopic_bush_source_float_column_digest(bush_modes: Sequence[BushMode]) -> str:
    if not bush_modes or any(len(b.displacements) != 1 for b in bush_modes):
        raise ValueError("direct microscopic rows must contain one split column")
    return microscopic_float_column_digest([(b.point_raw, b.displacements[0]) for b in bush_modes])


def microscopic_provenance_basis_digest(provenances: Sequence[MicroscopicColumnProvenance]) -> str:
    ordered = sorted(((p.source_order_key, p) for p in provenances), key=lambda item: item[0])
    if len({k for k, _ in ordered}) != len(ordered):
        raise ValueError("microscopic source basis contains duplicate source columns")
    return microscopic_extension_digest([
        {"source_order_key": k, "exact_source_token": p.exact_source_token, "exact_row_digest": p.exact_row_digest, "exact_vector_digest": p.exact_vector_digest}
        for k, p in ordered
    ])


def microscopic_source_basis_digest(modes: Sequence[DistortionMode]) -> str:
    provs = []
    for m in modes:
        if m.microscopic_provenance is None:
            raise ValueError("microscopic source basis lacks exact provenance")
        provs.append(m.microscopic_provenance)
    return microscopic_provenance_basis_digest(provs)


def validate_microscopic_domain_extension_bindings(bindings: Sequence[tuple[ModeIdentity, MicroscopicColumnProvenance, MicroscopicDomainExtensionEvidence | None]]) -> None:
    groups: dict[tuple[str, str], list[tuple[ModeIdentity, MicroscopicColumnProvenance, MicroscopicDomainExtensionEvidence]]] = {}
    for ident, prov, ext in bindings:
        if ext is None:
            continue
        oid = str(ident.orbit_id).strip()
        if not oid:
            raise ValueError("domain extension lacks a physical orbit identity")
        if ext.canonical_source_column_token != prov.exact_source_token:
            raise ValueError("domain extension is bound to another source column")
        if ext.canonical_source_order_key != prov.source_order_key:
            raise ValueError("domain extension is bound to another source index")
        groups.setdefault((ext.canonical_source_basis_digest, oid), []).append((ident, prov, ext))

    for (exp_digest, _), grp in groups.items():
        res = [item[2] for item in grp]
        if len({e.mode_count for e in res}) != 1 or len(grp) != res[0].mode_count:
            raise ValueError("domain-extension source basis is incomplete")
        facts = {(
            e.schema_version, e.relation_status, e.comparison_domain_kind, e.comparison_point_count, e.full_point_count,
            e.reference_rank, e.comparison_point_digest, e.full_point_digest, e.transport_digest, e.reference_basis_digest,
            e.change_of_basis_digest, e.extended_basis_digest, e.reference_condition_number, e.canonical_condition_number,
            e.change_of_basis_condition_number, e.rank_relative_tolerance, e.cartesian_absolute_tolerance_angstrom,
            e.maximum_condition_number, e.maximum_cartesian_residual_angstrom, e.residual_tolerance_angstrom,
            e.maximum_normalized_residual, e.residual_norm, e.matrix_convention,
        ) for e in res}
        if len(facts) != 1:
            raise ValueError("domain-extension group evidence is inconsistent")
        if microscopic_provenance_basis_digest([item[1] for item in grp]) != exp_digest:
            raise ValueError("domain extension does not match its direct source basis")
        if len({e.canonical_source_column_token for e in res}) != len(grp):
            raise ValueError("domain extension reuses a source column")
        by_out = {e.canonical_output_column_index: e for e in res}
        if len(by_out) != len(grp) or set(by_out) != set(range(len(grp))):
            raise ValueError("domain extension loses canonical column order")
        ordered = [by_out[i] for i in range(len(grp))]
        skeys = [e.canonical_source_order_key for e in ordered]
        if skeys != sorted(skeys):
            raise ValueError("domain extension canonical output order differs from exact source order")
        cob = [[ordered[c].coefficient_column[r] for c in range(len(grp))] for r in range(len(grp))]
        if microscopic_extension_digest(cob) != ordered[0].change_of_basis_digest:
            raise ValueError("domain extension change-of-basis digest mismatch")
        arr = np.asarray(cob, dtype=float)
        sv = np.linalg.svd(arr, compute_uv=False)
        largest, eps = (float(sv[0]) if sv.size else 0.0), np.finfo(float).eps
        if int(np.count_nonzero(sv > eps * max(arr.shape, default=1) * largest)) != len(grp) or sv.size < len(grp):
            raise ValueError("domain extension change-of-basis rank loss")
        smallest = float(sv[len(grp) - 1])
        rtol = ordered[0].rank_relative_tolerance
        cond, exp_max = largest / smallest, 1.0 / max(rtol, eps)
        if not np.isfinite(cond) or smallest <= max(eps, rtol * largest) or cond > ordered[0].maximum_condition_number:
            raise ValueError("domain extension change-of-basis is ill-conditioned")
        if not np.isclose(ordered[0].change_of_basis_condition_number, cond, rtol=64.0 * eps, atol=64.0 * eps * max(1.0, cond)):
            raise ValueError("domain extension change-of-basis condition mismatch")
        if not np.isclose(ordered[0].maximum_condition_number, exp_max, rtol=64.0 * eps, atol=64.0 * eps * exp_max):
            raise ValueError("domain extension condition limit mismatch")
        if microscopic_extension_digest({"full_point_digest": ordered[0].full_point_digest, "ordered_column_digests": tuple(e.extended_column_digest for e in ordered)}) != ordered[0].extended_basis_digest:
            raise ValueError("domain extension full-basis digest mismatch")


def _component_label(index: int) -> str:
    if index < 0:
        raise ValueError("component index must be non-negative")
    chars: list[str] = []
    v = index
    while True:
        chars.append(chr(ord("a") + v % 26))
        v = v // 26 - 1
        if v < 0:
            return "".join(reversed(chars))


def _kpoint_stem(irrep: str) -> str:
    m = re.match(r"^(?:m)?([A-Z]+)", irrep)
    if m is None:
        raise ValueError(f"cannot resolve the k-point label for {irrep}")
    return m.group(1)


class IsoWrapper(BaseWrapper):
    """ISOTROPY (iso) 命令行程序封装。"""

    def __init__(self) -> None:
        super().__init__()
        self.binary = self.cfg.iso_bin
        self._iso_worker: _IsoInteractiveWorker | None = None
        self._kpoints_cache: dict[int, list[KPointInfo]] = {}
        self._direction_transport_cache: dict[tuple[int, str, str, int, int, tuple[str, ...]], _InvariantDirectionTransport] = {}

    def close(self) -> None:
        with self._runtime_lock:
            w, self._iso_worker = getattr(self, "_iso_worker", None), None
            if w is not None:
                w.close()
            super().close()

    def _can_use_persistent_iso(self) -> bool:
        mode = getattr(self, "_mode", None)
        if mode not in ("wsl", "native"):
            return False
        base_ok = (
            all(k not in self.__dict__ for k in ("_run_session", "run_stdin", "_run_program", "_wsl", "_stage_text"))
            and type(self).run_stdin is BaseWrapper.run_stdin
            and type(self)._run_program is BaseWrapper._run_program
            and type(self)._wsl is BaseWrapper._wsl
            and type(self)._stage_text is BaseWrapper._stage_text
        )
        return base_ok and (self._can_use_persistent_wsl() if mode == "wsl" else True)

    def _ensure_iso_worker(self, timeout: float) -> _IsoInteractiveWorker:
        isodata = self._isodata_path()
        w = getattr(self, "_iso_worker", None)
        if w is not None and (not w.alive() or w.isodata != isodata):
            w.close()
            w = self._iso_worker = None
        if w is None:
            w = self._iso_worker = _IsoInteractiveWorker(mode=self._mode, binary=self._wsl_bin_path(self.binary), isodata=isodata, stage_dir=self._stage_dir, timeout=timeout)
        return w

    @staticmethod
    def _session(text: str) -> str:
        return f"PAGE NOBREAK\nSCREEN 200\n{text}QUIT\n"

    def _run_session(self, commands: str, timeout: float | None = None) -> str:
        if self._can_use_persistent_iso():
            eff_t = float(timeout if timeout is not None else self.cfg.timeout)
            with self._runtime_lock:
                self._require_open()
                self._runtime_used = True
                try:
                    output = self._ensure_iso_worker(eff_t).run(commands, timeout=eff_t)
                except subprocess.TimeoutExpired as exc:
                    self._iso_worker = None
                    terr = WrapperTimeoutError("iso", eff_t)
                    try:
                        self.close()
                    except Exception as cerr:
                        raise terr from cerr
                    raise terr from exc
                except WrapperRunError:
                    self._iso_worker = None
                    raise
        else:
            output = self.run_stdin(self.binary, self._session(commands), timeout=timeout)
        # ISO may still print a generic table and exit normally after rejecting
        # VALUE KVALUE. Never certify that table for the requested parameters.
        # The optional generation prompt consumes our negative reply only
        # on a cache miss. With a cached table it is a trailing extra command.
        if commands.rstrip().upper().endswith("DISPLAY ISOTROPY\nN"):
            output = re.sub(r"(?im)^[ \t]*\*+[ \t]*syntax error:[ \t]*N[ \t\r\n*]*\Z", "", output)
        if error := re.search(r"(?im)^[ \t]*\**[ \t]*syntax\s+error\b[^\r\n]*", output):
            raise OutputParseError("iso", error.group(0).strip())
        return output

    @staticmethod
    def _embedding_commands(subgroup: SubgroupInfo) -> list[str]:
        if int(subgroup.space_group_number or 0) <= 0:
            raise ValueError("child embedding requires a positive space-group number")
        basis, origin = microscopic_subgroup_embedding_tokens(subgroup)
        return [
            f"VALUE SUBGROUP {int(subgroup.space_group_number)}",
            "VALUE BASIS " + " ".join(",".join(r) for r in basis),
            "VALUE ORIGIN " + ",".join(origin),
        ]

    @classmethod
    def _microscopic_query_commands(
        cls, parent_sg: int, subgroup: SubgroupInfo, irrep_labels: Sequence[str], wyckoff_letters: Sequence[str], *, direction_symbols: Mapping[str, str],
    ) -> tuple[tuple[str, ...], tuple[str, ...], tuple[str, ...]]:
        irreps = tuple(dict.fromkeys(str(v).strip() for v in irrep_labels if str(v).strip()))
        letters = tuple(dict.fromkeys(str(v).strip() for v in wyckoff_letters if str(v).strip()))
        if not irreps or not letters:
            return irreps, letters, ()
        cmds = [f"VALUE PARENT {int(parent_sg)}", "SHOW IRREP", "SHOW WYCKOFF", "SHOW WYCKOFF IRREP", "SHOW MICROSCOPIC VECTOR"]
        for ir in irreps:
            d = str(direction_symbols.get(ir) or "").strip()
            if not d:
                raise ValueError(f"exact invariant direction selector is missing for {ir}")
            cmds.extend((f"VALUE KPOINT {_kpoint_stem(ir)}", f"VALUE IRREP {ir}", f"VALUE DIRECTION {d}",
                         *cls._embedding_commands(subgroup), "VALUE WYCKOFF " + " ".join(letters), "DISPLAY DISTORTION"))
        return irreps, letters, tuple(cmds)

    @staticmethod
    def _normalized_direction_vector(value: str) -> str:
        return re.sub(r"\s+", "", str(value))

    @classmethod
    def _direction_components(cls, value: str) -> str:
        return cls._normalized_direction_vector(value).replace(";", ",")

    @staticmethod
    def _direction_coefficient_matrix(value: str) -> tuple[tuple[Fraction, ...], ...]:
        return direction_coefficient_matrix(value)

    @staticmethod
    def _direction_subspace_projector(matrix: tuple[tuple[Fraction, ...], ...]) -> tuple[tuple[Fraction, ...], ...]:
        return rational_column_space_projector(matrix)

    @classmethod
    def _direction_subspaces_same_component_order(cls, left: str, right: str) -> bool:
        if cls._direction_components(left) == cls._direction_components(right):
            return True
        try:
            return cls._direction_subspace_projector(cls._direction_coefficient_matrix(left)) == cls._direction_subspace_projector(cls._direction_coefficient_matrix(right))
        except (ValueError, ZeroDivisionError):
            return False

    @staticmethod
    def _direction_resolution_key(parent_sg: int, invariant: InvariantDirection) -> tuple[int, str, str, int, int, tuple[str, ...]]:
        return (int(parent_sg), str(invariant.irrep_label).strip(), re.sub(r"\s+", "", str(invariant.direction_raw)),
                int(invariant.subgroup_number), int(invariant.size), tuple(invariant.k_parameters))

    def _direction_transport_for_invariant(self, parent_sg: int, invariant: InvariantDirection) -> _InvariantDirectionTransport:
        label = str(invariant.irrep_label).strip()
        cache = getattr(self, "_direction_transport_cache", None)
        if cache is None:
            cache = self._direction_transport_cache = {}
        key = self._direction_resolution_key(parent_sg, invariant)
        if key in cache:
            return cache[key]
        sg_kw = {"k_parameters": tuple(invariant.k_parameters), "generate_if_missing": True} if invariant.k_parameters else {}
        rows = self.list_subgroups(int(parent_sg), _kpoint_stem(label), label, **sg_kw)
        matching = [r for r in rows if int(getattr(r, "space_group_number", 0)) == int(invariant.subgroup_number) and int(getattr(r, "size", 0)) == int(invariant.size)]
        cands = {
            _InvariantDirectionTransport(str(r.opd_symbol).strip(), 1, str(r.opd_dir_raw).strip())
            for r in matching if not getattr(r, "ambiguous_iso_symbol", False) and str(r.opd_symbol).strip() and self._direction_subspaces_same_component_order(invariant.direction_raw, r.opd_dir_raw)
        }
        if not cands:
            cands = {
                _InvariantDirectionTransport(str(r.opd_symbol).strip(), int(dom.domain_number), str(dom.opd_dir_raw).strip())
                for r in matching if str(r.opd_symbol).strip()
                for dom in self.get_domains(int(parent_sg), r, tuple(invariant.k_parameters))
                if str(dom.opd_dir_raw).strip() and self._direction_subspaces_same_component_order(invariant.direction_raw, dom.opd_dir_raw)
            }
        if len(cands) > 1 and len({c.symbol for c in cands}) == 1:
            inv_norm = re.sub(r"[;\s]+", ",", str(invariant.direction_raw).strip())
            exact_sign = [c for c in cands if re.sub(r"[;\s]+", ",", c.direction_raw) == inv_norm]
            cands = {min(exact_sign or list(cands), key=lambda c: c.domain_number)}
        if len(cands) != 1:
            raise ValueError(f"exact invariant direction does not resolve to one ISO OPD/domain: irrep={label}, direction={invariant.direction_raw}, transports={sorted(f'{c.symbol}@{c.domain_number}' for c in cands)}")
        cache[key] = next(iter(cands))
        return cache[key]

    def _direction_symbol_for_invariant(self, parent_sg: int, invariant: InvariantDirection) -> str:
        return self._direction_transport_for_invariant(parent_sg, invariant).symbol

    @staticmethod
    def _legacy_iso_vector_transport_is_safe(selector: str) -> bool:
        compact = re.sub(r"\s+", "", str(selector)).upper()
        if not compact.startswith("VECTOR,"):
            return False
        comps = compact.removeprefix("VECTOR,").split(",")
        return bool(comps) and all(c == "0" or re.fullmatch(r"[+-]?[A-Z]", c) for c in comps)

    def _microscopic_direction_transport(self, parent_sg: int, invariant: InvariantDirection, subgroup: SubgroupInfo | None = None) -> _InvariantDirectionTransport:
        sel = self._direction_vector_selector(invariant.direction_raw)
        if self._legacy_iso_vector_transport_is_safe(sel):
            return _InvariantDirectionTransport(sel, 1, str(invariant.direction_raw).strip())
        if (subgroup is not None and not getattr(subgroup, "ambiguous_iso_symbol", False) and str(invariant.irrep_label).strip() == str(subgroup.irrep_label or "").strip()
                and int(invariant.subgroup_number) == int(subgroup.space_group_number or 0)
                and int(invariant.size) == int(subgroup.size or 0) and str(subgroup.opd_symbol or "").strip()
                and self._direction_subspaces_same_component_order(invariant.direction_raw, subgroup.opd_dir_raw)):
            return _InvariantDirectionTransport(str(subgroup.opd_symbol).strip(), 1, str(subgroup.opd_dir_raw).strip())
        return self._direction_transport_for_invariant(parent_sg, invariant)

    @classmethod
    def _direction_vector_selector(cls, value: str) -> str:
        by_cf: dict[str, set[str]] = {}
        for var in re.findall(r"[A-Za-z]", str(value)):
            by_cf.setdefault(var.casefold(), set()).add(var)
        if any(len(s) > 1 for s in by_cf.values()):
            raise ValueError("direction vector mixes case-distinct parameter names")
        mat = cls._direction_coefficient_matrix(value)
        pcount = len(mat[0])
        if pcount > 26:
            raise ValueError("ISO VECTOR supports at most 26 named parameters")
        proj = cls._direction_subspace_projector(mat)
        if sum((proj[i][i] for i in range(len(proj))), Fraction(0)) != pcount:
            raise ValueError("direction vector contains redundant free parameters")
        int_cols: list[list[int]] = []
        for col in range(pcount):
            vals = [row[col] for row in mat]
            den = lcm(*(v.denominator for v in vals))
            ints = [int(v * den) for v in vals]
            g = gcd(*(abs(v) for v in ints if v))
            ints = [v // g for v in ints]
            if next(v for v in ints if v) < 0:
                ints = [-v for v in ints]
            int_cols.append(ints)
        comps: list[str] = []
        for r in range(len(mat)):
            expr = ""
            for c in range(pcount):
                v = int_cols[c][r]
                if v:
                    sign = "-" if v < 0 else ("" if not expr else "+")
                    fac = "" if abs(v) == 1 else str(abs(v))
                    expr += f"{sign}{fac}{chr(ord('A') + c)}"
            comps.append(expr or "0")
        return "VECTOR," + ",".join(comps)

    @classmethod
    def _direction_selector_rank(cls, selector: str) -> int | None:
        compact = re.sub(r"\s+", "", str(selector))
        if not compact.upper().startswith("VECTOR,"):
            return None
        mat = cls._direction_coefficient_matrix(f"({compact[7:]})")
        proj = cls._direction_subspace_projector(mat)
        rk = sum((proj[i][i] for i in range(len(proj))), Fraction(0))
        if rk.denominator != 1 or rk != len(mat[0]):
            raise ValueError("VECTOR selector contains redundant parameters")
        return int(rk)

    def list_invariant_directions(self, parent_sg: int, subgroup: SubgroupInfo, *, primary_k_parameters: Sequence[str] | None = None) -> list[InvariantDirection]:
        cmds = [f"VALUE PARENT {int(parent_sg)}"]
        if primary_k_parameters is not None:
            if not subgroup.k_point_label or not subgroup.irrep_label:
                raise ValueError("parametric invariant directions require a primary k point and irrep")
            cmds.extend((f"VALUE KPOINT {subgroup.k_point_label}", f"VALUE IRREP {subgroup.irrep_label}"))
            if primary_k_parameters:
                cmds.append(self._kvalue_command(primary_k_parameters))
        cmds.extend((*self._embedding_commands(subgroup), "SHOW IRREP", "SHOW KPOINT", "SHOW DIRECTION VEC", "DISPLAY DIRECTION"))
        stdout = self._run_session("\n".join(cmds) + "\n")
        try:
            return [InvariantDirection(**row) for row in parse_invariant_direction_table(stdout)]
        except (ValueError, IndexError) as exc:
            raise OutputParseError("iso", f"解析精确子群嵌入的不变方向失败: {exc}") from exc

    def get_macroscopic_tensor_basis(self, parent_sg: int, *, rank_signature: str = "[12]", subgroup: SubgroupInfo | None = None) -> MacroscopicTensorBasis:
        cbasis = ("xx", "yy", "zz", "yz", "xz", "xy")
        dirs: tuple[InvariantDirection, ...] = ()
        if subgroup is not None:
            try:
                dirs = tuple(self.list_invariant_directions(parent_sg, subgroup))
            except (OutputParseError, WrapperRunError, WrapperTimeoutError, ValueError, IndexError):
                return MacroscopicTensorBasis.unresolved(rank_signature=rank_signature, coefficient_basis=cbasis, reason="iso_invariant_direction_output_unavailable")
            if not dirs:
                return MacroscopicTensorBasis.unresolved(rank_signature=rank_signature, coefficient_basis=cbasis, reason="iso_invariant_direction_output_empty")
        try:
            stdout = self._run_session(f"VALUE PARENT {int(parent_sg)}\nVALUE RANK {rank_signature}\nSHOW MACROSCOPIC\nSHOW IRREP\nDISPLAY DISTORTION\n")
        except (WrapperRunError, WrapperTimeoutError):
            return MacroscopicTensorBasis.unresolved(rank_signature=rank_signature, coefficient_basis=cbasis, reason="iso_macroscopic_tensor_output_unavailable", invariant_directions=dirs)
        try:
            rows = parse_macroscopic_tensor_blocks(stdout, cbasis)
        except (ValueError, IndexError, ZeroDivisionError):
            return MacroscopicTensorBasis.unresolved(rank_signature=rank_signature, coefficient_basis=cbasis, reason="iso_macroscopic_tensor_parse_error", invariant_directions=dirs)
        if not rows:
            return MacroscopicTensorBasis.unresolved(rank_signature=rank_signature, coefficient_basis=cbasis, reason="iso_macroscopic_tensor_output_empty", invariant_directions=dirs)
        mults: dict[str, int] = {}
        for r in rows:
            mults[str(r["global_irrep"])] = mults.get(str(r["global_irrep"]), 0) + 1
        ords: dict[str, int] = {}
        blocks, has_dec = [], False
        for r in rows:
            lbl = str(r["global_irrep"])
            ords[lbl] = ords.get(lbl, 0) + 1
            comps = tuple(SymbolicTensorComponent(**item) for item in r["components"])
            if any(c.quality == "unresolved" for c in comps):
                return MacroscopicTensorBasis.unresolved(rank_signature=rank_signature, coefficient_basis=cbasis, reason="unsupported_iso_macroscopic_tensor_expression", invariant_directions=dirs)
            has_dec = has_dec or any(c.quality == "printed_decimal" for c in comps)
            blocks.append(MacroscopicTensorBlock(lbl, comps, int(r["source_order"]), ords[lbl] if mults[lbl] > 1 else None))
        return MacroscopicTensorBasis(rank_signature, cbasis, tuple(blocks), "partial" if has_dec else "verified", "iso_printed_decimal_coefficients" if has_dec else None, dirs)

    def get_microscopic_vector_blocks(
        self, parent_sg: int, subgroup: SubgroupInfo, irrep_labels: Sequence[str], wyckoff_letters: Sequence[str], *, direction_symbols: Mapping[str, str],
    ) -> list[MicroscopicVectorBlock]:
        req_ir, req_let, cmds = self._microscopic_query_commands(parent_sg, subgroup, irrep_labels, wyckoff_letters, direction_symbols=direction_symbols)
        if not cmds:
            return []
        return self._microscopic_vector_blocks_from_stdout(self._run_session("\n".join(cmds) + "\n"), req_ir, req_let, direction_symbols=direction_symbols)

    def _microscopic_vector_blocks_from_stdout(
        self, stdout: str, requested_irreps: Sequence[str], requested_letters: Sequence[str], *, direction_symbols: Mapping[str, str],
    ) -> list[MicroscopicVectorBlock]:
        if err := re.search(r"(?im)^\s*\*+\s*(?:syntax\s+)?error\b[^\r\n]*", stdout):
            raise OutputParseError("iso", "微观位移 VECTOR 查询被 ISO 拒绝: " + err.group(0).strip())
        try:
            rows = parse_microscopic_vector_blocks(stdout)
        except (ValueError, IndexError, ZeroDivisionError) as exc:
            raise OutputParseError("iso", f"解析微观位移模式失败: {exc}") from exc
        allowed_ir, allowed_let = set(requested_irreps), set(requested_letters)
        if unexpected := sorted({(str(r["global_irrep"]), str(r["wyckoff_letter"])) for r in rows if str(r["global_irrep"]) not in allowed_ir or str(r["wyckoff_letter"]) not in allowed_let}):
            raise OutputParseError("iso", "微观位移 VECTOR 查询返回未请求的块: " + ", ".join(f"{ir}/{lt}" for ir, lt in unexpected))
        blocks: list[MicroscopicVectorBlock] = []
        for r in rows:
            exp_d, rep_d = str(direction_symbols.get(r["global_irrep"]) or "").strip(), str(r["direction_symbol"] or "").strip()
            if exp_d and rep_d and rep_d != exp_d:
                raise OutputParseError("iso", f"微观位移模式的方向与查询不一致: {r['global_irrep']} {rep_d} != {exp_d}")
            brows = tuple(MicroscopicVectorRow(tuple(it["point_raw"]), tuple(it["displacements"]), tuple(it.get("displacement_half_steps", ()))) for it in r["rows"])
            blocks.append(MicroscopicVectorBlock(r["global_irrep"], r["wyckoff_letter"], r["site_irrep"], brows, int(r["source_order"]), rep_d or exp_d))
        exp_ranks = {lbl: self._direction_selector_rank(sel) for lbl, sel in direction_symbols.items()}
        for b in blocks:
            if (erk := exp_ranks.get(b.global_irrep)) is not None and b.column_count != erk:
                raise OutputParseError("iso", f"微观位移 VECTOR 查询返回错误列数: {b.global_irrep}/{b.wyckoff_letter}/{b.site_irrep} expected={erk} actual={b.column_count}")
        return blocks

    def _parametric_microscopic_query_results(
        self, parent_sg: int, subgroup: SubgroupInfo, invariants: Sequence[InvariantDirection], wyckoff_letters: Sequence[str],
    ) -> tuple[list[_MicroscopicResolvedQuery], tuple[str, ...]]:
        letters = tuple(dict.fromkeys(str(v).strip() for v in wyckoff_letters if str(v).strip()))
        if not invariants or not letters:
            return [], ()
        cmds = [f"VALUE PARENT {int(parent_sg)}", "SHOW IRREP", "SHOW WYCKOFF", "SHOW WYCKOFF IRREP", "SHOW MICROSCOPIC VECTOR"]
        selectors, t_dirs, t_doms = [], [], []
        for inv in invariants:
            ir = str(inv.irrep_label).strip()
            sel = self._direction_vector_selector(inv.direction_raw)
            tr = self._microscopic_direction_transport(parent_sg, inv, subgroup)
            selectors.append(sel)
            t_dirs.append(tr.symbol)
            t_doms.append(tr.domain_number)
            cmds.extend((f"VALUE KPOINT {_kpoint_stem(ir)}", f"VALUE IRREP {ir}"))
            if inv.k_parameters:
                cmds.append(self._kvalue_command(inv.k_parameters))
            cmds.extend((f"VALUE DIRECTION {tr.symbol}", f"VALUE DOMAIN {tr.domain_number}", *self._embedding_commands(subgroup), "VALUE WYCKOFF " + " ".join(letters), "DISPLAY DISTORTION"))

        stdout = self._run_session("\n".join(cmds) + "\n")
        req_irs = tuple(dict.fromkeys(it.irrep_label for it in invariants))
        all_blocks = self._microscopic_vector_blocks_from_stdout(stdout, req_irs, letters, direction_symbols={})
        lines = stdout.splitlines()
        starts = [i for i, ln in enumerate(lines) if re.match(r"^\s*\*+\s*Irrep\s+\(ML\)(?:\s|$)", ln)]
        table_blocks: list[list[MicroscopicVectorBlock]] = []
        if starts:
            for off, st in enumerate(starts):
                end = starts[off + 1] if off + 1 < len(starts) else len(lines)
                if parsed := self._microscopic_vector_blocks_from_stdout("\n".join(lines[st:end]), req_irs, letters, direction_symbols={}):
                    labels = {b.global_irrep for b in parsed}
                    if len(labels) != 1:
                        raise OutputParseError("iso", "参数 k 的单次微观位移查询返回了多个 irrep: " + ", ".join(sorted(labels)))
                    table_blocks.append(parsed)
        elif all_blocks:
            if len({b.global_irrep for b in all_blocks}) != 1:
                raise OutputParseError("iso", "参数 k 微观位移输出缺少查询边界，无法唯一归属多个 irrep")
            table_blocks.append(all_blocks)

        sig = lambda b: (b.global_irrep, b.direction_symbol, b.wyckoff_letter, b.site_irrep, b.rows)
        if [sig(b) for t in table_blocks for b in t] != [sig(b) for b in all_blocks]:
            raise OutputParseError("iso", "参数 k 微观位移表边界不能无损还原完整 ISO 输出")

        qpos: dict[str, list[int]] = {}
        for i, inv in enumerate(invariants):
            qpos.setdefault(inv.irrep_label, []).append(i)
        by_lbl: dict[str, list[tuple[int, list[MicroscopicVectorBlock]]]] = {}
        for to, tbl in enumerate(table_blocks):
            by_lbl.setdefault(tbl[0].global_irrep, []).append((to, tbl))
        assigned: list[list[MicroscopicVectorBlock]] = [[] for _ in invariants]
        mapped_order: list[tuple[int, int]] = []
        for lbl, positions in qpos.items():
            tbls = by_lbl.get(lbl, [])
            if tbls and len(tbls) != len(positions):
                raise OutputParseError("iso", f"参数 k 的重复 irrep 查询含有无法唯一归属的空结果: {lbl} tables={len(tbls)} queries={len(positions)}")
            for pos, (to, tbl) in zip(positions, tbls, strict=False):
                assigned[pos] = tbl
                mapped_order.append((to, pos))
        mpos = [p for _, p in sorted(mapped_order)]
        if mpos != sorted(mpos):
            raise OutputParseError("iso", "参数 k 微观位移查询返回的 irrep 顺序与请求不一致")

        resolved: list[_MicroscopicResolvedQuery] = []
        for inv, sel, td, tdom, qblks in zip(invariants, selectors, t_dirs, t_doms, assigned, strict=True):
            erk = self._direction_selector_rank(sel)
            if any(b.global_irrep != inv.irrep_label or (str(b.direction_symbol or "").strip() not in {"", td, str(tdom)}) or (erk is not None and b.column_count != erk) for b in qblks):
                raise OutputParseError("iso", f"参数 k 微观位移查询返回了错误的 irrep 或列数: expected={inv.irrep_label}")
            resolved.append(_MicroscopicResolvedQuery(inv, sel, td, tdom, tuple(replace(b, direction_symbol=sel) for b in qblks)))
        return resolved, tuple(cmds)

    def _build_microscopic_modes_from_queries(
        self, parent_sg: int, subgroup: SubgroupInfo, queries: Sequence[_MicroscopicResolvedQuery], *,
        source_subgroup_context_kind: str, primary_direction_selector: str | None, query_commands: Sequence[str],
    ) -> list[DistortionMode]:
        dir_ev = "".join(
            f"DIRECTION EVIDENCE {i} {q.invariant.irrep_label} kparams={','.join(q.invariant.k_parameters)} "
            f"k={','.join(q.invariant.k_coordinates)} raw={q.invariant.direction_raw} selector={q.direction_selector} "
            f"transport={q.transport_direction} domain={q.transport_domain_number} normalized={self._normalized_direction_vector(q.invariant.direction_raw)}\n"
            for i, q in enumerate(queries)
        )
        q_digest = hashlib.sha256((f"iso-microscopic-query-v12\nSUBGROUP CONTEXT {source_subgroup_context_kind}\nPRIMARY DIRECTION SELECTOR {primary_direction_selector}\n{dir_ev}" + "\n".join(query_commands) + "\n").encode("utf-8")).hexdigest()
        src_basis, src_origin = microscopic_subgroup_embedding_tokens(subgroup)
        src_tlat = microscopic_subgroup_translation_lattice(subgroup)
        listed_kps: list[KPointInfo] | None = None
        kp_failed = False

        def _listed_special_k(lbl: str) -> tuple[str, ...]:
            nonlocal listed_kps, kp_failed
            if listed_kps is None and not kp_failed:
                try:
                    listed_kps = self.list_k_points(parent_sg)
                except (OutputParseError, WrapperRunError, WrapperTimeoutError, ValueError, IndexError):
                    kp_failed, listed_kps = True, []
            matches = []
            for it in listed_kps or []:
                if it.label == lbl and not it.parameters and it.is_special and len(it.coordinates) == 3:
                    try:
                        matches.append(tuple(str(Fraction(str(v).strip())) for v in it.coordinates))
                    except (ValueError, ZeroDivisionError):
                        pass
            return matches[0] if len(matches) == 1 else ()

        modes: list[DistortionMode] = []
        for q_ord, q in enumerate(queries):
            inv, blocks = q.invariant, list(q.blocks)
            mults: dict[tuple[str, str, str], int] = {}
            for b in blocks:
                k = (b.global_irrep, b.wyckoff_letter, b.site_irrep)
                mults[k] = mults.get(k, 0) + 1
            ords: dict[tuple[str, str, str], int] = {}
            for b in blocks:
                ck = (b.global_irrep, b.wyckoff_letter, b.site_irrep)
                ords[ck] = ords.get(ck, 0) + 1
                cidx = ords[ck] if mults[ck] > 1 else None
                disp_ir = f"{b.site_irrep}_{cidx}" if cidx is not None else b.site_irrep
                m_st = re.match(r"^(?:m)?([A-Z]+)", b.global_irrep)
                klbl = m_st.group(1) if m_st else subgroup.k_point_label
                ktoks = tuple(str(v) for v in inv.k_coordinates) or tuple(official_special_k_coords(parent_sg, klbl, []))
                if not ktoks and b.global_irrep == subgroup.irrep_label:
                    ktoks = tuple(str(v) for v in subgroup.k_coordinates)
                if not ktoks:
                    ktoks = _listed_special_k(klbl)
                try:
                    ktoks = tuple(str(Fraction(v)) for v in ktoks)
                except (ValueError, ZeroDivisionError):
                    ktoks = ()
                kj = ",".join(ktoks)
                for col in range(b.column_count):
                    comp = _component_label(col)
                    ak = resolve_active_k_star_coordinates(ktoks, parent_sg, b.direction_symbol, col, subgroup_translation_lattice=src_tlat) if ktoks else None
                    prov = MicroscopicColumnProvenance.from_exact_column(
                        query_digest=q_digest, query_order=q_ord, query_irrep_label=b.global_irrep,
                        source_parent_sg=parent_sg, source_k_coordinates=ktoks,
                        source_active_k_coordinates=ak.coordinates if ak is not None else (),
                        source_active_k_resolution_kind=ak.resolution_kind if ak is not None else None,
                        source_subgroup_space_group_number=subgroup.space_group_number,
                        source_subgroup_basis=src_basis, source_subgroup_origin=src_origin,
                        source_subgroup_irrep_label=subgroup.irrep_label if source_subgroup_context_kind == "single_irrep" else None,
                        source_subgroup_opd_symbol=subgroup.opd_symbol if source_subgroup_context_kind == "single_irrep" else None,
                        source_subgroup_primary_direction_selector=primary_direction_selector,
                        source_subgroup_context_kind=source_subgroup_context_kind, block=b, column_index=col,
                    )
                    bushes = [BushMode(b.global_irrep, subgroup.opd_symbol, b.wyckoff_letter, parse_coords_token("(" + ",".join(row.point_raw) + ")"), list(row.point_raw), [[float(v) for v in row.displacements[col]]]) for row in b.rows]
                    ident = ModeIdentity(int(parent_sg), b.global_irrep, ktoks, b.wyckoff_letter, site_irrep=b.site_irrep, copy_index=cidx, component_index=col, component_label=comp, source="iso_microscopic", status="partial" if ktoks else "unresolved", reason="awaiting_bush_or_smodes_subspace_validation" if ktoks else "exact_special_k_identity_unresolved")
                    modes.append(DistortionMode(b.global_irrep, b.column_count, "displacive", [list(bm.displacements[0]) for bm in bushes], b.wyckoff_letter, klbl, subgroup.opd_symbol, inv.direction_raw, bushes, f"{b.global_irrep}[{kj}]__{b.wyckoff_letter}__{disp_ir}({comp})", disp_ir, kj, comp, mode_identity=ident, microscopic_provenance=prov))
        return modes

    def calc_microscopic_distortion_modes(self, parent_sg: int, subgroup: SubgroupInfo, wyckoff_letters: Sequence[str], *, irrep_labels: Sequence[str] | None = None) -> list[DistortionMode]:
        invs = self.list_invariant_directions(parent_sg, subgroup)
        by_ir: dict[str, list[InvariantDirection]] = {}
        for inv in invs:
            by_ir.setdefault(inv.irrep_label, []).append(inv)
        plbl = str(subgroup.irrep_label or "").strip()
        pinvs = by_ir.get(plbl, [])
        if len(pinvs) != 1:
            raise ValueError(f"primary irrep does not have one exact invariant direction: {plbl or '<missing>'}")
        pdir = self._direction_symbol_for_invariant(parent_sg, pinvs[0])
        psel = self._direction_vector_selector(pinvs[0].direction_raw)
        if pdir != str(subgroup.opd_symbol or "").strip():
            raise ValueError(f"primary invariant direction does not match the selected subgroup OPD: {plbl} {pdir} != {subgroup.opd_symbol}")
        req_lbls = list(dict.fromkeys(inv.irrep_label for inv in invs)) if irrep_labels is None else list(dict.fromkeys(str(l).strip() for l in irrep_labels if str(l).strip()))
        sel_invs = []
        for lbl in req_lbls:
            ms = by_ir.get(lbl, [])
            if len(ms) != 1:
                raise ValueError(f"requested irrep does not have one exact invariant direction: {lbl}")
            sel_invs.append(ms[0])
        dsyms = {it.irrep_label: self._direction_vector_selector(it.direction_raw) for it in sel_invs}
        req_ir, req_let, qcmds = self._microscopic_query_commands(parent_sg, subgroup, req_lbls, wyckoff_letters, direction_symbols=dsyms)
        if not qcmds:
            return []
        blocks = self.get_microscopic_vector_blocks(parent_sg, subgroup, req_ir, req_let, direction_symbols=dsyms)
        queries = [_MicroscopicResolvedQuery(inv, dsyms[inv.irrep_label], dsyms[inv.irrep_label], 1, tuple(b for b in blocks if b.global_irrep == inv.irrep_label)) for inv in sel_invs]
        return self._build_microscopic_modes_from_queries(parent_sg, subgroup, queries, source_subgroup_context_kind="single_irrep", primary_direction_selector=psel, query_commands=qcmds)

    def calc_parametric_microscopic_distortion_modes(
        self, parent_sg: int, subgroup: SubgroupInfo, wyckoff_letters: Sequence[str], *, primary_k_parameters: Sequence[str], irrep_labels: Sequence[str] | None = None,
    ) -> list[DistortionMode]:
        invs = self.list_invariant_directions(parent_sg, subgroup, primary_k_parameters=primary_k_parameters)
        pk = tuple(str(Fraction(v)) for v in subgroup.k_coordinates)
        pmatches = [inv for inv in invs if inv.irrep_label == str(subgroup.irrep_label or "").strip() and tuple(inv.k_coordinates) == pk]
        if len(pmatches) != 1:
            raise ValueError(f"primary parameter-k irrep does not have one exact invariant direction: {subgroup.irrep_label} k={','.join(pk)}")
        if not self._direction_subspaces_same_component_order(pmatches[0].direction_raw, subgroup.opd_dir_raw):
            raise ValueError("primary parameter-k invariant direction disagrees with the selected subgroup direction")
        psel = self._direction_vector_selector(pmatches[0].direction_raw)
        req = None if irrep_labels is None else {str(l).strip() for l in irrep_labels if str(l).strip()}
        sel = [inv for inv in invs if req is None or inv.irrep_label in req]
        if req is not None and (missing := req.difference(inv.irrep_label for inv in sel)):
            raise ValueError("requested parameter-k irreps have no exact invariant direction: " + ", ".join(sorted(missing)))
        queries, qcmds = self._parametric_microscopic_query_results(parent_sg, subgroup, sel, wyckoff_letters)
        return self._build_microscopic_modes_from_queries(parent_sg, subgroup, queries, source_subgroup_context_kind="single_irrep", primary_direction_selector=psel, query_commands=qcmds)

    def calc_embedding_microscopic_distortion_modes(self, parent_sg: int, subgroup: SubgroupInfo, wyckoff_letters: Sequence[str]) -> list[DistortionMode]:
        if str(getattr(subgroup, "method3_route_resolution", "")) != "exact_fixed_space":
            raise ValueError("embedding microscopic modes require an exact-fixed-space route")
        if any((str(subgroup.k_point_label or "").strip(), tuple(subgroup.k_coordinates or ()), tuple(subgroup.k_parameters or ()),
                str(subgroup.k_active_raw or "").strip(), str(subgroup.irrep_label or "").strip(), str(subgroup.opd_symbol or "").strip(),
                str(subgroup.opd_dir_raw or "").strip(), tuple(subgroup.opd_vector or ()))):
            raise ValueError("exact-fixed-space subgroup cannot claim one primary k, IR, OPD, or direction")
        invs = self.list_invariant_directions(parent_sg, subgroup)
        if not invs:
            raise ValueError("exact-fixed-space embedding has no ISO invariant directions")
        queries, qcmds = self._parametric_microscopic_query_results(parent_sg, subgroup, invs, wyckoff_letters)
        return self._build_microscopic_modes_from_queries(parent_sg, subgroup, queries, source_subgroup_context_kind="exact_fixed_space", primary_direction_selector=None, query_commands=qcmds)

    def list_k_points(self, parent_sg: int) -> list[KPointInfo]:
        sg = int(parent_sg)
        cache = getattr(self, "_kpoints_cache", None)
        if cache is not None and sg in cache:
            return [KPointInfo(kp.label, list(kp.coordinates), list(kp.parameters), kp.is_special, kp.kovalev, kp.star) for kp in cache[sg]]
        stdout = self._run_session(f"VALUE PARENT {sg}\nSHOW KPOINT\nSHOW STAR\nDISPLAY KPOINT\n")
        try:
            res = [KPointInfo(**row) for row in parse_kpoint_table(stdout)]
        except (ValueError, IndexError) as exc:
            raise OutputParseError("iso", f"解析 k 点列表失败: {exc}") from exc
        if cache is not None:
            cache[sg] = res
        return [KPointInfo(kp.label, list(kp.coordinates), list(kp.parameters), kp.is_special, kp.kovalev, kp.star) for kp in res]

    def _resolved_star(self, parent_sg: int, k_point: str, values: Sequence[str] | None):
        point = next((p for p in self.list_k_points(parent_sg) if p.label == k_point), None)
        if point is None:
            raise OutputParseError("iso", f"Missing coordinate template for {k_point}")
        if values and not point.star:
            raise OutputParseError("iso", f"Missing STAR column for {k_point}")
        return point, iso_star_coordinates(point, values, parent_sg=parent_sg)

    def list_irreps(self, parent_sg: int, k_point: str, k_parameters: Sequence[str] | None = None) -> list[IrrepInfo]:
        if k_parameters:
            self._resolved_star(parent_sg, k_point, k_parameters)
        cmds = [f"VALUE PARENT {parent_sg}", f"VALUE KPOINT {k_point}"]
        if k_parameters:
            cmds.append(self._kvalue_command(k_parameters))
        cmds.extend(("SHOW IRREP", "SHOW DIMENSION", "SHOW ACTIVE", "DISPLAY IRREP"))
        stdout = self._run_session("\n".join(cmds) + "\n")
        try:
            return [IrrepInfo(**row) for row in parse_irrep_table(stdout, require_active=True)]
        except (ValueError, IndexError) as exc:
            raise OutputParseError("iso", f"解析不可约表示列表失败: {exc}") from exc

    @staticmethod
    def _kvalue_command(k_parameters: Sequence[str]) -> str:
        vals = [str(as_fraction(str(v).strip())) for v in k_parameters]
        return f"VALUE KVALUE {len(vals)},{','.join(vals)}"

    def list_subgroups(
        self, parent_sg: int, k_point: str, irrep_label: str, k_parameters: Sequence[str] | None = None,
        opd_symbol: str | None = None, start_index: int = 0, generate_if_missing: bool = False,
    ) -> list[SubgroupInfo]:
        resolved = self._resolved_star(parent_sg, k_point, k_parameters) if k_parameters else None
        cmds = [f"VALUE PARENT {parent_sg}", f"VALUE KPOINT {k_point}", f"VALUE IRREP {irrep_label}"]
        if k_parameters:
            cmds.append(self._kvalue_command(k_parameters))
        # A four-character Dir can match multiple records. Resolve it against
        # the entire family before filtering, never by the truncated label.
        filter_after = bool(opd_symbol and len(opd_symbol) >= 4)
        if opd_symbol and not filter_after:
            cmds.append(f"VALUE DIRECTION {opd_symbol}")
        cmds.extend(("SHOW SUBGROUP", "SHOW INDEX", "SHOW SIZE", "SHOW DIRECTION VEC", "SHOW BASIS", "SHOW ORIGIN", "SHOW MAXIMAL", "DISPLAY ISOTROPY"))
        extra = "\n" if generate_if_missing else "n\n"
        timeout = float(get_config().generation_timeout) if generate_if_missing else None
        stdout = self._run_session("\n".join(cmds) + "\n" + extra, timeout=timeout)
        try:
            rows = parse_subgroup_table(stdout)
        except (ValueError, IndexError) as exc:
            raise OutputParseError("iso", f"解析子群表失败: {exc}") from exc
        if not rows:
            if detect_missing_subgroup_db(stdout):
                summary = "\n".join(stdout.splitlines()[-25:]) if stdout else "(无输出)"
                if generate_if_missing:
                    raise WrapperRunError("iso", 1, f"k 点 {k_point} 的子群数据库缺失，按 generate_if_missing=True 生成后仍无子群表。iso 输出末尾：\n{summary}")
                raise MissingSubgroupDatabaseError("iso", 1, f"k 点 {k_point} 的子群数据库在本地不存在，需要在线生成。如确认需要，请以 generate_if_missing=True 重试。")
            if detect_blocked_generation(stdout):
                summary = "\n".join(stdout.splitlines()[-30:]) if stdout else "(无输出)"
                raise WrapperRunError("iso", 1, f"k 点 {k_point} 的参数未正确指定（parameters not selected for k vector），k_parameters={k_parameters}。iso 输出末尾：\n{summary}")
        if filter_after:
            rows = [r for r in rows if r["opd_symbol"] == opd_symbol]
        if not rows:
            return []
        point, star = resolved or self._resolved_star(parent_sg, k_point, k_parameters)
        kcoords = list(star[0])
        kparams = list(k_parameters) if k_parameters else []
        return [self._subgroup_from_row(r, index=start_index + i, k_point=k_point, irrep_label=irrep_label, k_parameters=kparams, k_coordinates=kcoords, parent_sg=parent_sg, iso_star=star if point.star else ()) for i, r in enumerate(rows)]

    @staticmethod
    def _include_irrep(ir: IrrepInfo, distortion_types) -> bool:
        if not ir.label.startswith("m"):
            return True
        if distortion_types is None:
            return False
        names = distortion_types if isinstance(distortion_types, (list, tuple, set)) else [distortion_types]
        return any(str(x).lower() == "magnetic" for x in names)

    @staticmethod
    def _subgroup_from_row(
        row: dict, *, index: int, k_point: str, irrep_label: str,
        k_parameters: list[str] | None = None, k_coordinates: list[str] | None = None, parent_sg: int = 0,
        iso_star: tuple[tuple[str, ...], ...] = (),
    ) -> SubgroupInfo:
        coords = list(k_coordinates or [])
        dir_raw, basis_raw, origin_raw = row.get("opd_dir_raw") or "", row.get("basis_raw") or "", row.get("origin_raw") or ""
        return SubgroupInfo(
            index=index, space_group_number=row["space_group_number"], space_group_symbol=row["space_group_symbol"],
            subgroup_index=row["subgroup_index"], size=row["size"], is_maximal=row["is_maximal"],
            opd_symbol=row["opd_symbol"], opd_vector=row["opd_vector"], basis_vectors=row["basis_vectors"],
            origin=row["origin"], k_point_label=k_point, irrep_label=irrep_label,
            k_parameters=list(k_parameters) if k_parameters else [], k_coordinates=coords, parent_sg=parent_sg,
            opd_dir_raw=dir_raw, basis_raw=basis_raw, origin_raw=origin_raw,
            ambiguous_iso_symbol=row.get("ambiguous_iso_symbol", False),
            k_active_raw=format_k_active(dir_raw, coords or ["0", "0", "0"], parent_sg or None, None, iso_star=iso_star),
        )

    def enumerate_all_special_subgroups(self, parent_sg: int, distortion_types=None) -> list[SubgroupInfo]:
        subgroups: list[SubgroupInfo] = []
        for kp in self.list_k_points(parent_sg):
            if not kp.is_special:
                continue
            irreps = [ir for ir in self.list_irreps(parent_sg, kp.label) if self._include_irrep(ir, distortion_types)]
            if not irreps:
                continue
            cmds = [f"VALUE PARENT {parent_sg}", f"VALUE KPOINT {kp.label}", "SHOW SUBGROUP", "SHOW INDEX", "SHOW SIZE", "SHOW DIRECTION VEC", "SHOW BASIS", "SHOW ORIGIN", "SHOW MAXIMAL"]
            for ir in irreps:
                cmds.extend((f"VALUE IRREP {ir.label}", "DISPLAY ISOTROPY", "DISPLAY SETTING"))
            chunks = self._run_session("\n".join(cmds) + "\n").split(_ISO_SENTINEL)
            kcoords = official_special_k_coords(parent_sg, kp.label, kp.coordinates)
            if len(chunks) < len(irreps) + 1:
                raise OutputParseError("iso", f"Incomplete special-point inventory for {kp.label}")
            for ir, chunk in zip(irreps, chunks[1:], strict=False):
                try:
                    rows = parse_subgroup_table(chunk)
                except (ValueError, IndexError) as exc:
                    raise OutputParseError("iso", f"解析 {kp.label}/{ir.label} 子群表失败: {exc}") from exc
                for r in rows:
                    subgroups.append(self._subgroup_from_row(r, index=len(subgroups), k_point=kp.label, irrep_label=ir.label, k_coordinates=kcoords, parent_sg=parent_sg, iso_star=kp.star))
        return subgroups

    def calc_distortion_modes(self, parent_sg: int, subgroup: SubgroupInfo, wyckoff_letters: Sequence[str]) -> list[DistortionMode]:
        if not wyckoff_letters:
            raise WrapperRunError("iso", 1, "未提供任何 Wyckoff 位置，无法计算模式。")
        if subgroup.k_parameters:
            raise WrapperRunError("iso", 1, f"k 点 {subgroup.k_point_label}（参数 {subgroup.k_parameters}）为参数（非对称）k 点：iso 二进制无法用 DISPLAY BUSH 计算原子位移模式。")
        cmds = [
            f"VALUE PARENT {parent_sg}", f"VALUE KPOINT {subgroup.k_point_label}", f"VALUE IRREP {subgroup.irrep_label}",
            f"VALUE DIRECTION {subgroup.opd_symbol}", "SHOW MODES", "SHOW MICROSCOPIC", "SHOW SUBGROUP",
            "SHOW DIRECTION VEC", "SHOW INDEX", "SHOW BASIS", "SHOW ORIGIN",
        ]
        for letter in dict.fromkeys(str(v).strip() for v in wyckoff_letters if str(v).strip()):
            cmds.extend((f"VALUE WYCKOFF {letter}", "DISPLAY BUSH"))
        stdout = self._run_session("\n".join(cmds) + "\n")
        if detect_blocked_generation(stdout):
            raise WrapperRunError("iso", 1, f"k 点 {subgroup.k_point_label} 的参数未正确指定，无法计算模式（{subgroup.k_parameters}）。")
        try:
            rows = parse_bush_table(stdout)
        except (ValueError, IndexError) as exc:
            raise OutputParseError("iso", f"解析模式基矢表失败: {exc}") from exc

        grouped: dict[tuple[str, str, str], list[BushMode]] = {}
        for row in rows:
            b = BushMode(**row)
            grouped.setdefault((b.irrep_label, b.opd_symbol, b.wyckoff_letter), []).append(b)
        modes: list[DistortionMode] = []
        k_coords = ",".join(str(v) for v in subgroup.k_coordinates)
        for (ir, opd, letter), bushes in grouped.items():
            dim = max((len(b.displacements) for b in bushes), default=0)
            if dim <= 0:
                continue
            m_st = re.match(r"^([A-Z]+)", ir)
            klbl = m_st.group(1) if m_st else subgroup.k_point_label
            for col in range(dim):
                crows = [BushMode(b.irrep_label, b.opd_symbol, b.wyckoff_letter, list(b.point), list(b.point_raw), [list(b.displacements[col])]) for b in bushes if col < len(b.displacements)]
                if not crows:
                    continue
                comp = _component_label(col)
                ident = ModeIdentity.unresolved(parent_sg=int(parent_sg), global_irrep=ir, k_coordinates=tuple(str(v) for v in subgroup.k_coordinates), wyckoff_letter=letter, reason="display_bush_has_no_site_irrep_identity")
                modes.append(DistortionMode(ir, dim, "displacive", [list(b.displacements[0]) for b in crows], letter, klbl, opd, bush_modes=crows, amplitude_key=f"{ir}__{letter}__{opd}__{comp}", k_coords_label=k_coords, opd_component=comp, mode_identity=ident))
        return modes

    def get_domains(self, parent_sg: int, subgroup: SubgroupInfo, k_parameters: Sequence[str] | None = None) -> list[DomainInfo]:
        if getattr(subgroup, "ambiguous_iso_symbol", False):
            raise ValueError("ISO Dir is truncated and cannot uniquely select a domain table")
        kp = subgroup.k_parameters if k_parameters is None else k_parameters
        cmds = [f"VALUE PARENT {parent_sg}", f"VALUE KPOINT {subgroup.k_point_label}", f"VALUE IRREP {subgroup.irrep_label}"]
        if kp:
            cmds.append(self._kvalue_command(kp))
        cmds.extend((f"VALUE DIRECTION {subgroup.opd_symbol}", "SHOW DOMAIN", "SHOW DOMAIN GENERATORS", "SHOW SUBGROUP", "SHOW INDEX", "SHOW BASIS", "SHOW ORIGIN", "SHOW DIRECTION VEC", "DISPLAY ISOTROPY"))
        stdout = self._run_session("\n".join(cmds) + "\n")
        try:
            return [DomainInfo(**row) for row in parse_domain_table(stdout)]
        except (ValueError, IndexError) as exc:
            raise OutputParseError("iso", f"解析畴表失败: {exc}") from exc


def validate_microscopic_distortion_mode_source(mode: DistortionMode, subgroup: SubgroupInfo) -> None:
    ident, prov = mode.mode_identity, mode.microscopic_provenance
    if ident is None or prov is None:
        raise ValueError("microscopic mode lacks verified source-column identity")
    validate_microscopic_mode_source(ident, prov, mode_id=ident.stable_token)
    if (mode.irrep_label != ident.global_irrep or mode.wyckoff_site != ident.wyckoff_letter or mode.wyckoff_orbit_id != ident.orbit_id
            or mode.site_irrep != ident.display_site_irrep or mode.opd_component != ident.component_label
            or mode.dimension != prov.source_block_column_count
            or tuple(t.strip() for t in str(mode.k_coords_label).split(",") if t.strip()) != tuple(ident.k_coordinates)):
        raise ValueError("mutable mode routing fields differ from ModeIdentity")
    try:
        dsel = IsoWrapper._direction_vector_selector(mode.opd_dir_raw)
    except ValueError as exc:
        raise ValueError("microscopic mode has an invalid exact OPD direction") from exc
    if dsel != prov.source_direction_symbol:
        raise ValueError("microscopic mode direction differs from source VECTOR selector")
    ck = prov.source_subgroup_context_kind
    if ck == "single_irrep":
        try:
            psel = IsoWrapper._direction_vector_selector(subgroup.opd_dir_raw)
        except ValueError as exc:
            raise ValueError("target subgroup has an invalid exact OPD direction") from exc
        if psel != prov.source_subgroup_primary_direction_selector:
            raise ValueError("microscopic mode primary direction differs from target subgroup")
        if mode.opd_symbol != prov.source_subgroup_opd_symbol:
            raise ValueError("microscopic mode OPD differs from source subgroup context")
    elif str(getattr(subgroup, "method3_route_resolution", "")) != "exact_fixed_space" or any((
        str(subgroup.k_point_label or "").strip(), tuple(subgroup.k_coordinates or ()), tuple(subgroup.k_parameters or ()),
        str(subgroup.k_active_raw or "").strip(), str(subgroup.irrep_label or "").strip(), str(subgroup.opd_symbol or "").strip(),
        str(subgroup.opd_dir_raw or "").strip(), tuple(subgroup.opd_vector or ()), str(mode.opd_symbol or "").strip(),
    )):
        raise ValueError("exact-fixed-space microscopic mode claims a primary subgroup route")
    if any(b.irrep_label != ident.global_irrep or b.wyckoff_letter != ident.wyckoff_letter
           or (ck == "single_irrep" and b.opd_symbol != prov.source_subgroup_opd_symbol)
           or (ck == "exact_fixed_space" and str(b.opd_symbol or "").strip()) for b in mode.bush_modes):
        raise ValueError("microscopic row routing fields differ from source context")
    basis, origin = microscopic_subgroup_embedding_tokens(subgroup)
    actual = (int(subgroup.parent_sg), int(subgroup.space_group_number), basis, origin,
              str(subgroup.irrep_label).strip() if ck == "single_irrep" else None,
              str(subgroup.opd_symbol).strip() if ck == "single_irrep" else None, ck)
    expected = (prov.source_parent_sg, prov.source_subgroup_space_group_number, prov.source_subgroup_basis, prov.source_subgroup_origin,
                prov.source_subgroup_irrep_label, prov.source_subgroup_opd_symbol, prov.source_subgroup_context_kind)
    if actual != expected:
        raise ValueError("microscopic mode query context differs from target subgroup")
