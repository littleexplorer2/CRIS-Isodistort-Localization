"""Distortion Page 批量导出：CIF / Save interactive distortion / Complete modes details / TOPAS.STR."""
from __future__ import annotations

import hashlib
import html
import io
import json
import math
import re
import tempfile
import zipfile
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from numbers import Integral
from pathlib import Path

import numpy as np
from pymatgen.core import Lattice, Structure

from backend.method4.strain_modes import (
    ENGINEERING_VOIGT_ORDER,
    HomogeneousStrainMode,
    HomogeneousStrainModeResult,
    engineering_voigt_to_tensor,
    finite_metric_coordinates,
)
from backend.utils.config_loader import get_config
from backend.utils.lattice import centering_multiplicity
from backend.utils.schoenflies import hm_symbol
from backend.wrappers import SubgroupInfo

from .displacive_export import DisplaciveExportData, ParentOrbitType

FORMAT_CIF, FORMAT_ISOVIZ, FORMAT_MODES, FORMAT_TOPAS = "cif", "isoviz", "modes", "topas"
SUPPORTED_FORMATS = (FORMAT_CIF, FORMAT_ISOVIZ, FORMAT_MODES, FORMAT_TOPAS)
_FORMAT_FILENAMES = {FORMAT_CIF: "subgroup.cif", FORMAT_ISOVIZ: "data.isoviz", FORMAT_MODES: "Complete modes details.html", FORMAT_TOPAS: "topas.str"}
_FORMAT_ALIASES = {
    "cif": FORMAT_CIF, "ciffile": FORMAT_CIF, "structurefile": FORMAT_CIF, "cif file": FORMAT_CIF,
    "isoviz": FORMAT_ISOVIZ, "isovizdistortion": FORMAT_ISOVIZ, "interactive": FORMAT_ISOVIZ, "save interactive distortion": FORMAT_ISOVIZ,
    "modes": FORMAT_MODES, "completemodes": FORMAT_MODES, "completemodesdetails": FORMAT_MODES, "modesdetails": FORMAT_MODES, "complete modes details": FORMAT_MODES,
    "topas": FORMAT_TOPAS, "topas.str": FORMAT_TOPAS, "str": FORMAT_TOPAS,
}
_DEFAULT_ATOMIC_RADIUS, _DEFAULT_BOND_MIN, _DEFAULT_BOND_MAX, _DEFAULT_APPLET_WIDTH = 0.4, 0.0, 2.5, 1024
_WINDOWS_BAD = re.compile(r'[<>:"/\\|?*\x00-\x1f]')
_WINDOWS_RESERVED = {"CON", "PRN", "AUX", "NUL", *(f"COM{n}" for n in range(1, 10)), *(f"LPT{n}" for n in range(1, 10))}
_MAX_FOLDER_COMPONENT_LENGTH = 120


def parse_export_formats(raw: str | Sequence[str] | None) -> list[str]:
    if raw is None:
        return [FORMAT_CIF]
    tokens = [p.strip() for p in raw.replace(";", ",").split(",") if p.strip()] if isinstance(raw, str) else [str(p).strip() for p in raw if str(p).strip()]
    out: list[str] = []
    for tok in tokens:
        key = _FORMAT_ALIASES.get(tok.lower())
        if key is None:
            raise ValueError(f"未知导出格式 {tok!r}；可选: CIF file / Save interactive distortion / Complete modes details / TOPAS.STR")
        if key not in out:
            out.append(key)
    if not out:
        raise ValueError("未选择任何导出格式")
    return out


def parse_export_method(raw: str | int | None) -> int:
    if raw is None or raw == "":
        return 2
    text = str(raw).strip().lower()
    if any(sep in text for sep in (",", "+", ";", "|", " ")):
        raise ValueError("只能选择一个 Method 导出，不能多选 / select exactly one Method")
    aliases = {"1": 1, "method1": 1, "m1": 1, "2": 2, "method2": 2, "m2": 2, "3": 3, "method3": 3, "m3": 3}
    if text not in aliases:
        raise ValueError(f"未知 Method {raw!r}；请选择 Method 1、2 或 3 (Method 4 无子群列表可批量导出)")
    return aliases[text]


def safe_name(text: str, fallback: str = "subgroup") -> str:
    raw = str(text or "").strip()
    cleaned = re.sub(r"_+", "_", re.sub(r"\s+", "_", _WINDOWS_BAD.sub("_", raw))).strip(" ._") or fallback
    if cleaned.split(".", 1)[0].upper() in _WINDOWS_RESERVED:
        cleaned = f"_{cleaned}"
    if len(cleaned) > _MAX_FOLDER_COMPONENT_LENGTH:
        digest = hashlib.sha256(raw.encode("utf-8")).hexdigest()[:10]
        cleaned = f"{cleaned[:_MAX_FOLDER_COMPONENT_LENGTH - len(digest) - 1].rstrip(' ._')}_{digest}"
    return cleaned


def subgroup_label(subgroup: SubgroupInfo) -> str:
    if str(getattr(subgroup, "method3_route_resolution", "")) == "exact_fixed_space":
        return "exact fixed space"
    return f"{safe_name(subgroup.irrep_label or '', 'IR')} {safe_name(subgroup.opd_symbol or '', 'OPD')}"


def subgroup_identity(subgroup: SubgroupInfo) -> dict:
    vals = lambda items: [] if items is None else [str(v) for v in items]
    return {
        "parent_sg": int(subgroup.parent_sg or 0), "space_group_number": int(subgroup.space_group_number or 0),
        "subgroup_index": int(subgroup.subgroup_index or 0), "size": int(subgroup.size or 0),
        "k_point_label": str(subgroup.k_point_label or ""), "k_coordinates": vals(subgroup.k_coordinates),
        "k_parameters": vals(subgroup.k_parameters), "irrep_label": str(subgroup.irrep_label or ""),
        "opd_symbol": str(subgroup.opd_symbol or ""), "opd_dir_raw": str(subgroup.opd_dir_raw or ""),
        "opd_vector": vals(subgroup.opd_vector), "basis_raw": str(subgroup.basis_raw or ""),
        "basis_vectors": [] if subgroup.basis_vectors is None else [vals(r) for r in subgroup.basis_vectors],
        "origin_raw": str(subgroup.origin_raw or ""), "origin": vals(subgroup.origin),
        "k_active_raw": str(subgroup.k_active_raw or ""), "method3_embedding_id": str(getattr(subgroup, "method3_embedding_id", "") or ""),
    }


def subgroup_identity_digest(subgroup: SubgroupInfo, length: int = 10) -> str:
    payload = json.dumps(subgroup_identity(subgroup), ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()[:length]


def method3_case_folder(subgroups: Iterable[SubgroupInfo], stable_case_id: str | None = None) -> str:
    if stable_case_id and str(stable_case_id).strip():
        return safe_name(stable_case_id, "M3")
    ids = sorted(json.dumps(subgroup_identity(sg), ensure_ascii=False, sort_keys=True, separators=(",", ":")) for sg in subgroups)
    digest = hashlib.sha256("\n".join(ids).encode("utf-8")).hexdigest()
    return f"M3-{digest[:10]}"


def folder_label_for_subgroup(subgroup: SubgroupInfo, *, export_method: int = 2, sequence: int | None = None) -> str:
    method = parse_export_method(export_method)
    ir, opd, sgn = safe_name(subgroup.irrep_label or "", "IR"), safe_name(subgroup.opd_symbol or "", "OPD"), int(subgroup.space_group_number or 0)
    if method == 1:
        return f"{ir}_{opd}_SG{sgn}"
    if method == 2:
        return f"{ir}_{opd}"
    return f"C{max(1, int(sequence if sequence is not None else int(subgroup.index) + 1)):02d}_SG{sgn}"


def _deduplicate_folder_name(base: str, subgroup: SubgroupInfo, used: set[str]) -> str:
    occupied = {n.casefold() for n in used}
    name = safe_name(base)
    if name.casefold() not in occupied:
        used.add(name)
        return name
    digest = subgroup_identity_digest(subgroup)
    candidate = safe_name(f"{name}_{digest}")
    suffix = 2
    while candidate.casefold() in occupied:
        candidate = safe_name(f"{name}_{digest}_{suffix}")
        suffix += 1
    used.add(candidate)
    return candidate


def unique_folder_name(subgroup: SubgroupInfo, used: set[str], *, export_method: int = 2, sequence: int | None = None) -> str:
    return _deduplicate_folder_name(folder_label_for_subgroup(subgroup, export_method=export_method, sequence=sequence), subgroup, used)


def format_filename(folder_label: str, fmt: str) -> str:
    _ = folder_label
    if fmt not in _FORMAT_FILENAMES:
        raise ValueError(f"未知格式: {fmt}")
    return _FORMAT_FILENAMES[fmt]


def _fmt_vec(values: Sequence[float], ndigits: int = 5) -> str:
    return "(" + ",".join(f"{float(v):.{ndigits}g}" for v in values) + ")"


def _fmt_basis(basis: Sequence[Sequence[float]]) -> str:
    return "{" + ",".join(_fmt_vec(row) for row in basis) + "}"


@dataclass
class StrainExportData:
    """Authoritative homogeneous-strain contract in engineering Voigt order ``(E11,E22,E33,2E23,2E13,2E12)``."""

    result: HomogeneousStrainModeResult
    amplitudes: tuple[float, ...] = ()
    max_amplitude: float = 0.1

    def __post_init__(self) -> None:
        count = len(self.result.modes)
        values = tuple(float(v) for v in self.amplitudes) or (0.0,) * count
        if len(values) != count or not all(np.isfinite(v) for v in values):
            raise ValueError("strain amplitudes must be finite and match the strain-mode count")
        if not np.isfinite(self.max_amplitude) or self.max_amplitude <= 0.0:
            raise ValueError("strain max amplitude must be positive and finite")
        if tuple(self.result.voigt_order) != tuple(ENGINEERING_VOIGT_ORDER):
            raise ValueError("strain result uses an unsupported Voigt ordering")
        if not self.result.export_ready:
            raise ValueError("strain basis is unresolved: canonical ISO rank-[12] modes were not validated against the metric fixed space")
        for expected, mode in enumerate(self.result.modes, start=1):
            if int(mode.index) != expected:
                raise ValueError("strain mode indices must be contiguous and one-based")
            if not (mode.label_status == "canonical_iso_macro" and mode.canonical_label and mode.irrep_label and mode.irrep_direction):
                raise ValueError("export-ready strain modes require verified ISO labels and directions")
            q_raw, q_unit = np.asarray(mode.q_raw, dtype=float), np.asarray(mode.q_unit, dtype=float)
            if q_raw.shape != (6,) or q_unit.shape != (6,) or not (np.all(np.isfinite(q_raw)) and np.all(np.isfinite(q_unit))):
                raise ValueError("each strain mode must contain six finite Voigt components")
            if not np.allclose(q_unit, float(mode.normfactor) * q_raw, rtol=2.0e-12, atol=2.0e-12):
                raise ValueError("strain q_unit must equal normfactor * q_raw")
        self.amplitudes = values

    @staticmethod
    def label(mode: HomogeneousStrainMode) -> str:
        if mode.canonical_label and mode.label_status == "canonical_iso_macro":
            return str(mode.canonical_label)
        raise ValueError("strain mode has no verified canonical ISO label")

    @classmethod
    def full_label(cls, mode: HomogeneousStrainMode, parent_symbol: str) -> str:
        compact, ir, direction = cls.label(mode), str(mode.irrep_label or ""), str(mode.irrep_direction or "")
        if ir and direction and compact.startswith(ir):
            compact = f"{ir}{direction}{compact[len(ir):]}"
        sym = str(parent_symbol).strip()
        return f"{sym}[0,0,0]{compact}" if sym else compact

    def items(self) -> tuple[tuple[HomogeneousStrainMode, str, float], ...]:
        return tuple((m, self.label(m), self.amplitudes[i]) for i, m in enumerate(self.result.modes))

    def cif_raw_component_values(self) -> np.ndarray:
        if not self.result.modes:
            return np.zeros(6, dtype=float)
        return np.column_stack([np.asarray(m.q_raw, dtype=float) for m in self.result.modes]) @ np.asarray(self.amplitudes, dtype=float)

    def applied_engineering_q(self) -> np.ndarray:
        if not self.result.modes:
            return np.zeros(6, dtype=float)
        return np.column_stack([np.asarray(m.q_unit, dtype=float) for m in self.result.modes]) @ np.asarray(self.amplitudes, dtype=float)


@dataclass
class SubgroupExportSpec:
    """单个子群一次导出所需的全部数据。"""

    subgroup: SubgroupInfo
    structure: Structure | None = None
    parent_structure: Structure | None = None
    parent_sg: int = 0
    parent_symbol: str = ""
    mode_displacements_sc: dict[str, np.ndarray] | None = None
    mode_labels: dict[str, str] | None = None
    amplitudes: dict[str, float] | None = None
    note: str = ""
    folder_name: str = ""
    cif_structure: Structure | None = None
    parent_wyckoff_sites: list | None = None
    parent_wyckoff_lines: list[str] | None = None
    distortion_types: list[str] = field(default_factory=list)
    strain_data: StrainExportData | None = None
    displacive_data: DisplaciveExportData | None = None
    require_verified_displacive_data: bool = False
    mode_keys: tuple[str, ...] = field(default=(), init=False)
    mode_global_irreps: dict[str, str] | None = field(default=None, init=False)
    atom_ids: tuple[str, ...] = field(default=(), init=False)
    parent_orbit_types: Mapping[str, ParentOrbitType] | None = field(default=None, init=False)
    _displacive_contract_required: bool = field(default=False, init=False, repr=False)

    def __post_init__(self) -> None:
        self._displacive_contract_required = bool(self.displacive_data is not None or self.require_verified_displacive_data)
        if self.strain_data is not None and "strain" not in {str(v).strip().lower() for v in self.distortion_types}:
            raise ValueError("strain_data is valid only when distortion_types includes 'strain'")
        if self.displacive_data is None:
            if self.structure is None:
                raise ValueError("export structure is required without displacive_data")
            return
        parallel = {
            "structure": self.structure, "parent_structure": self.parent_structure,
            "parent_sg": self.parent_sg or None, "parent_symbol": self.parent_symbol or None,
            "mode_displacements_sc": self.mode_displacements_sc, "mode_labels": self.mode_labels,
            "amplitudes": self.amplitudes, "cif_structure": self.cif_structure,
        }
        if supplied := [k for k, v in parallel.items() if v is not None]:
            raise ValueError("displacive_data is the only source for " + ", ".join(supplied))
        self._bind_displacive_data()

    def _bind_displacive_data(self) -> None:
        data = self.displacive_data
        if data is None:
            return
        data.validate_subgroup(self.subgroup)
        rows = data.modes()
        self.parent_structure = data.snapshot_parent()
        self.parent_sg = data.parent_space_group_number
        self.parent_symbol = hm_symbol(self.parent_sg) or str(self.parent_sg)
        self.structure = data.snapshot_reference()
        self.cif_structure = data.snapshot_final()
        self.mode_displacements_sc = {r.key: np.array(r.raw_fractional, dtype=float, copy=True) for r in rows}
        self.mode_keys = tuple(r.key for r in rows)
        self.mode_labels = {r.key: r.label for r in rows}
        self.mode_global_irreps = {r.key: r.global_irrep_label for r in rows}
        self.atom_ids, self.parent_orbit_types = data.atom_ids, data.parent_orbit_types
        self.amplitudes = {r.key: r.amplitude_as_angstrom for r in rows}

    def require_ordered_sites(self, writer: str) -> None:
        for cell in (self.structure, self.parent_structure, self.cif_structure):
            if cell is not None and not cell.is_ordered:
                raise ValueError(f"{writer} requires fully occupied, ordered sites. Use structural CIF for partial occupancy.")

    def assert_displacive_export_ready(self) -> None:
        if self._displacive_contract_required and self.displacive_data is None:
            raise ValueError("displacive export contract was removed or missing after preparation; exact emitted-setting frame, child atom order and unmixed ISO source-column provenance are required")
        if self.displacive_data is not None:
            self._bind_displacive_data()
        if self.require_verified_displacive_data and self.mode_displacements_sc and self.displacive_data is None:
            raise ValueError("displacive export is unresolved: exact emitted-setting frame, child atom order and unmixed ISO source-column provenance are required")


def _with_lattice(structure: Structure, lattice_matrix: np.ndarray) -> Structure:
    return Structure(
        Lattice(lattice_matrix), [s.species for s in structure], structure.frac_coords,
        charge=structure.charge, coords_are_cartesian=False, site_properties=structure.site_properties,
        labels=[s.label for s in structure], properties=structure.properties,
    )


def resolve_strained_export_structure(spec: SubgroupExportSpec) -> Structure:
    """Return the structure whose lattice closes the shared ``B @ M @ P`` strain contract."""
    reference, final, strain = spec.structure, spec.cif_structure, spec.strain_data
    if strain is None:
        return final if final is not None else reference
    if spec.parent_structure is None:
        raise ValueError("strain export requires the actual parent structure")
    parent_lat = np.asarray(spec.parent_structure.lattice.matrix, dtype=float)
    bvals = spec.subgroup.basis_vectors
    basis = np.asarray(bvals, dtype=float) if bvals and len(bvals) == 3 else np.eye(3)
    if basis.shape != (3, 3) or not np.all(np.isfinite(basis)) or abs(float(np.linalg.det(basis))) <= np.finfo(float).eps:
        raise ValueError("strain export requires a finite nonsingular 3x3 child basis")

    tol = float(get_config().lattice_tolerance)
    rel_metric = lambda a, e: float(np.linalg.norm(a @ a.T - e @ e.T) / max(float(np.linalg.norm(e @ e.T)), 1.0))

    exp_ref = basis @ parent_lat
    if (res := rel_metric(np.asarray(reference.lattice.matrix, dtype=float), exp_ref)) > tol:
        raise ValueError(f"strain export reference child lattice is incompatible with B @ P (relative metric residual {res:.6g} > {tol:.6g})")
    applied_q = strain.applied_engineering_q()
    multiplier = np.eye(3) + engineering_voigt_to_tensor(applied_q)
    finite_metric_coordinates(parent_lat @ parent_lat.T, multiplier,
                              np.column_stack([mode.q_unit for mode in strain.result.modes]),
                              relative_tolerance=tol, rotations=strain.result.rotations_fractional)
    exp_final = basis @ multiplier @ parent_lat
    if not np.all(np.isfinite(exp_final)) or abs(float(np.linalg.det(exp_final))) <= np.finfo(float).eps:
        raise ValueError("strain export reconstructed a singular final lattice")

    if spec.displacive_data is not None:
        if final is None:
            raise ValueError("verified displacive export data has no final child structure")
        disp_lat = np.asarray(final.lattice.matrix, dtype=float)
        if not np.allclose(disp_lat, exp_ref, rtol=2.0e-12, atol=tol):
            res = float(np.linalg.norm(disp_lat - exp_ref) / max(float(np.linalg.norm(exp_ref)), 1.0))
            raise ValueError(f"verified displacive final lattice is incompatible with its B @ P reference frame (relative lattice residual {res:.6g} > {tol:.6g})")
        return _with_lattice(final, exp_final)
    if final is not None:
        if (res := rel_metric(np.asarray(final.lattice.matrix, dtype=float), exp_final)) > tol:
            raise ValueError(f"explicit final CIF structure is incompatible with B @ M @ P (relative metric residual {res:.6g} > {tol:.6g})")
        return final
    return reference if np.allclose(applied_q, 0.0, rtol=0.0, atol=1.0e-15) else _with_lattice(reference, exp_final)


def render_cif(structure: Structure, spec: SubgroupExportSpec | None = None) -> str:
    from .isodistort_cif import render_isodistort_cif  # noqa: PLC0415

    if spec is not None:
        spec.assert_displacive_export_ready()
    return render_isodistort_cif(structure, spec)


def render_isoviz(spec: SubgroupExportSpec) -> str:
    from .isodistort_isoviz import render_isodistort_isoviz  # noqa: PLC0415

    return render_isodistort_isoviz(spec)


def render_complete_modes(spec: SubgroupExportSpec) -> str:
    """Return the plain-text Python view of the same mode data."""
    return _mode_report(spec, tabular=False)


def _complete_modes_html(spec: SubgroupExportSpec) -> str:
    """Standalone local report. No scripts, remote styles or archived assets."""
    body = html.escape(_mode_report(spec, tabular=True))
    title = "ISODISTORT: complete modes details"
    return (
        '<!doctype html>\n<html lang="en"><head><meta charset="utf-8">'
        '<meta name="generator" content="CRIS local ISODISTORT">'
        f'<title>{title}</title></head>\n<body><h1>{title}</h1>\n'
        f'<pre>{body}</pre>\n</body></html>\n'
    )


def _mode_report(spec: SubgroupExportSpec, *, tabular: bool) -> str:
    spec.assert_displacive_export_ready()
    if spec.displacive_data is not None:
        from .isodistort_cif import _validated_subgroup_sites  # noqa: PLC0415

        _validated_subgroup_sites(spec, spec.structure)
    sg, sc, strain = spec.subgroup, spec.structure, spec.strain_data
    exact_fs = spec.displacive_data is not None and spec.displacive_data.subgroup_identity.context_kind == "exact_fixed_space"
    sg_desc = (
        f"Subgroup: exact fixed-space coupled embedding   {sg.space_group_number} {sg.space_group_symbol}"
        if exact_fs
        else f"Subgroup: {subgroup_label(sg)}   {sg.space_group_number} {sg.space_group_symbol}   k={sg.k_point_label}  IR={sg.irrep_label}  OPD={sg.opd_symbol}"
    )
    lines = [
        "Complete modes details", "Official option: origintype=completemodesdetails",
        "See https://landau3.byu.edu/isodistorthelp.php#modesdetails", "",
        f"Parent space group: {spec.parent_sg} {spec.parent_symbol}".rstrip(), sg_desc,
        f"Basis = {_fmt_basis(sg.basis_vectors) if sg.basis_vectors else '(identity)'}  origin = {_fmt_vec(sg.origin) if sg.origin else '(0,0,0)'}  s={sg.size}  i={sg.subgroup_index}", "",
    ]
    if spec.note:
        lines.extend([f"Note: {spec.note}", ""])

    def append_superstructure(title: str, struct: Structure) -> None:
        lat = struct.lattice
        if tabular:
            lines.extend([
                title,
                f"a={lat.a:.9f}, b={lat.b:.9f}, c={lat.c:.9f}, alpha={lat.alpha:.9f}, beta={lat.beta:.9f}, gamma={lat.gamma:.9f}",
                "atom        x               y               z             occ",
            ])
            for j, site in enumerate(struct, start=1):
                xyz = " ".join(f"{float(x):15.9f}" for x in site.frac_coords)
                lines.append(f"{site.species_string + str(j):<10} {xyz} {sum(site.species.values()):10.7f}")
            return
        lines.extend([
            title,
            f"  a={lat.a:.5f}  b={lat.b:.5f}  c={lat.c:.5f}  alpha={lat.alpha:.5f}  beta={lat.beta:.5f}  gamma={lat.gamma:.5f}",
            f"{'atom':>6s} {'el':<4s} {'x':>10s} {'y':>10s} {'z':>10s}",
            *(f"{i:6d} {s.species_string:<4s} {float(s.frac_coords[0]):10.6f} {float(s.frac_coords[1]):10.6f} {float(s.frac_coords[2]):10.6f}" for i, s in enumerate(struct, start=1)),
        ])

    if tabular:
        metadata, lines = lines[4:], []
        if spec.parent_structure is not None:
            append_superstructure(f"Parent structure ({spec.parent_sg} {spec.parent_symbol})", spec.parent_structure)
        lines.extend(["", "Subgroup details", *metadata])
    if not tabular and strain is None and spec.displacive_data is None:
        append_superstructure("Lattice parameters of the supercell:", sc)
    else:
        append_superstructure("Undistorted superstructure:", sc)
        lines.append("")
        append_superstructure("Distorted superstructure:", resolve_strained_export_structure(spec))

    structures = lines
    lines = []
    if tabular and strain is not None:
        lines.extend(["", "Parent-cell strain mode definitions", "e1    e2    e3    e4    e5    e6"])
        for mode, _, _ in strain.items():
            lines.append(f"{strain.full_label(mode, spec.parent_symbol)} normfactor = {float(mode.normfactor):.12g}")
            lines.append("  " + "  ".join(f"{float(v): .12g}" for v in mode.q_raw))
        lines.extend(["", "Parent-cell strain mode amplitudes", "mode    amplitude"])
        lines.extend(f"{strain.full_label(mode, spec.parent_symbol)}  {amp:.12g}" for mode, _, amp in strain.items())
    elif strain is not None:
        lines.extend([
            "", "Parent-cell homogeneous strain mode definitions",
            "Parent-lattice-basis engineering order q = (E11, E22, E33, 2E23, 2E13, 2E12).",
            "M=I+E; column basis C -> C@M, row parent lattice P -> M@P, and child lattice L=B@M@P.",
            "q_unit = normfactor * q_raw and has unit tensor Frobenius norm. CIF raw components use sum(amplitude*q_raw); applied M uses sum(amplitude*q_unit).",
            f"Basis source: {strain.result.basis_source}; fixed-space validation max error={strain.result.fixed_space_validation_max_error:.6g}.",
        ])
        for mode, _, amp in strain.items():
            lines.extend([
                "", f"Mode {strain.full_label(mode, spec.parent_symbol)}  label_status={mode.label_status}",
                f"  normfactor = {float(mode.normfactor):.10g}",
                f"  q_raw  = ({' '.join(f'{float(v): .8f}' for v in mode.q_raw)})",
                f"  q_unit = ({' '.join(f'{float(v): .8f}' for v in mode.q_unit)})",
                f"  amplitude = {amp:.10g}",
            ])
        lines.extend([
            "", "Official CIF raw-coordinate components:",
            "  " + "  ".join(f"{n}={float(v):.10g}" for n, v in zip(ENGINEERING_VOIGT_ORDER, strain.cif_raw_component_values(), strict=True)),
            "Applied engineering q used in M:",
            "  " + "  ".join(f"{n}={float(v):.10g}" for n, v in zip(ENGINEERING_VOIGT_ORDER, strain.applied_engineering_q(), strict=True)),
        ])

    strain_lines = lines
    lines = structures
    if tabular and not spec.mode_displacements_sc:
        lines.extend(["", "(no displacive modes available for this subgroup)", *strain_lines])
        return "\n".join(lines) + "\n"
    if not tabular:
        lines.extend(strain_lines)
    lines.extend([
        "", "Displacive mode definitions (every atom in the unit cell)",
        "Mode vectors are given in unitless superlattice coordinates; the largest component of each mode is scaled to 1.0. normfactor makes the sum of squares of Cartesian changes over one primitive unit cell equal to 1.0 (Angstrom for displacive modes); rows displayed for a centered conventional cell include its centering-equivalent atoms.",
    ])
    if not spec.mode_displacements_sc:
        lines.append("(no displacive modes available for this subgroup)")
        return "\n".join(lines) + "\n"

    s_ratio = int(sg.size or 0)
    if s_ratio <= 0:
        raise ValueError("subgroup primitive-cell size ratio s must be positive for mode amplitudes")
    scale_ap = 1.0 / float(np.sqrt(s_ratio))
    c_mult = _centering_multiplicity(sg.space_group_symbol)
    bmat = np.asarray(sc.lattice.matrix, dtype=float)
    auth_modes = {r.key: r for r in spec.displacive_data.modes()} if spec.displacive_data is not None else {}
    amp_rows: list[str] = []
    if tabular:
        lines.append("atom        x        y        z        dx       dy       dz")
    for label, disp in spec.mode_displacements_sc.items():
        arr = np.asarray(disp, dtype=float)
        if arr.size == 0:
            continue
        if (auth := auth_modes.get(label)) is None:
            mc = float(np.max(np.abs(arr)))
            unit = arr / mc if mc > 1e-16 else arr
            cart = unit @ bmat
            ssq_p = float(np.sum(cart * cart)) / c_mult
            norm = (1.0 / np.sqrt(ssq_p)) if ssq_p > 1e-30 else 0.0
            as_amp = float((spec.amplitudes or {}).get(label, 0.0))
            dmax = abs(as_amp) * norm * float(np.max(np.linalg.norm(cart, axis=1))) if norm > 0.0 else 0.0
        else:
            unit, norm, as_amp = auth.raw_fractional, auth.normfactor_per_angstrom, auth.amplitude_as_angstrom
            dmax = abs(as_amp) / auth.max_amplitude_angstrom
        pretty = (spec.mode_labels or {}).get(label, label)
        if tabular:
            lines.extend(["", f"{pretty} normfactor = {norm:.12g}"])
            for j, vec in enumerate(unit, start=1):
                if amp_rows and not np.any(vec):
                    continue
                atom = sc[j - 1]
                values = " ".join(f"{float(x): .12g}" for x in (*atom.frac_coords, *vec))
                lines.append(f"{atom.species_string + str(j):<10} {values}")
            short = pretty[pretty.index("["):] if "[" in pretty else pretty
            amp_rows.append(f"{short}  {as_amp:.12g}  {as_amp * scale_ap:.12g}  {dmax:.12g}")
            continue
        lines.extend(["", f"Mode {label}  {pretty}", f"  normfactor = {norm:.6g} Angstrom^-1"])
        for j, vec in enumerate(unit, start=1):
            if np.max(np.abs(vec)) >= 1e-10:
                lines.append(f"  atom {j:4d}  {sc[j - 1].species_string:<4s}  ({float(vec[0]): .6f}, {float(vec[1]): .6f}, {float(vec[2]): .6f})")
        amp_rows.append(f"  {label:<16s}  As={as_amp:10.6f}  Ap={as_amp * scale_ap:10.6f}  dmax={dmax:10.6f} Angstrom")

    if tabular:
        lines.extend(["", "Displacive mode amplitudes", "mode    As        Ap        dmax",
                      *amp_rows, *strain_lines])
        return "\n".join(lines) + "\n"
    lines.extend(["", "Mode amplitudes (As = supercell-normalized, Ap = parent-cell-normalized)",
                  "Ap = As * sqrt(Vp/Vs); dmax is the largest Cartesian atomic displacement.", *(amp_rows or ["  (none)"])])
    return "\n".join(lines) + "\n"


def _centering_multiplicity(symbol: str | None) -> int:
    return centering_multiplicity((symbol or "P").lstrip("0123456789 ").strip()[:1].upper())


def compact_mode_label(pretty: str, *, topas_space_before_ir: bool = False) -> str:
    text = (pretty or "").strip()
    if not text:
        return text

    def _tri(match: re.Match[str]) -> str:
        parts = []
        for raw in (v.strip() for v in match.group(1).split(",")):
            try:
                val = float(raw)
                parts.append(str(round(val)) if abs(val - round(val)) < 1e-8 else f"{val:g}")
            except ValueError:
                parts.append(raw)
        return "[" + ",".join(parts) + "]"

    text = re.sub(r"\[([^\[\]]+)\]", _tri, text, count=1)
    if topas_space_before_ir:
        text = re.sub(r"(\[[^\]]*:(?:dsp|rot|mag|occ)\])([A-Za-z])", r"\1 \2", text)
    return text


def cart_normalized_mode_matrix(arr: np.ndarray, lattice_matrix: np.ndarray, *, centering_mult: int = 1) -> tuple[np.ndarray, float]:
    """Normalize one nonzero fractional mode column in numerical Angstrom units."""
    if isinstance(centering_mult, bool) or not isinstance(centering_mult, Integral) or centering_mult <= 0:
        raise ValueError("centering_mult must be a positive integer")
    if np.iscomplexobj(arr) or np.iscomplexobj(lattice_matrix):
        raise ValueError("Mode and lattice must contain real values")
    try:
        mat, bmat, sqrt_n = np.asarray(arr, dtype=float), np.asarray(lattice_matrix, dtype=float), math.sqrt(int(centering_mult))
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError("Mode, lattice, and normalization must be representable") from exc
    if mat.ndim != 2 or mat.shape[1] != 3 or mat.size == 0 or not np.all(np.isfinite(mat)):
        raise ValueError("Mode must be a finite nonempty Nx3 matrix")
    if bmat.shape != (3, 3) or not np.all(np.isfinite(bmat)):
        raise ValueError("Lattice must be a finite nonsingular 3x3 matrix")
    sgn, logdet = np.linalg.slogdet(bmat)
    if sgn == 0 or not np.isfinite(logdet):
        raise ValueError("Lattice must be a finite nonsingular 3x3 matrix")
    max_comp = float(np.max(np.abs(mat)))
    if max_comp == 0:
        raise ValueError("Cannot normalize a zero mode column")

    def require_normal(values: np.ndarray, nonzero: np.ndarray) -> None:
        sel = np.abs(values[nonzero])
        if np.any(sel < np.finfo(float).tiny):
            raise ValueError("Mode normalization component underflow is not supported")
        if not np.all(np.isfinite(sel)):
            raise ValueError("Mode normalization components are not numerically representable")

    with np.errstate(under="ignore"):
        unit = mat / max_comp
        lat_scale = float(np.max(np.abs(bmat)))
        lat_unit = bmat / lat_scale
    require_normal(unit, mat != 0)
    require_normal(lat_unit, (bmat != 0) & np.any(unit != 0, axis=0)[:, None])
    cart = np.zeros_like(unit)
    for axis in range(3):
        left, right = unit[:, axis, None], lat_unit[axis, :]
        with np.errstate(under="ignore"):
            prod = left * right
        require_normal(prod, (left != 0) & (right != 0))
        cart = cart + prod
        require_normal(cart, cart != 0)
    cart_scale = float(np.max(np.abs(cart)))
    if cart_scale == 0 or not np.isfinite(cart_scale):
        raise ValueError("Cartesian mode direction is not numerically representable")
    with np.errstate(under="ignore"):
        cart_unit = cart / cart_scale
    require_normal(cart_unit, cart != 0)
    cart_norm = float(np.linalg.norm(cart_unit))
    if not math.isfinite(cart_norm) or cart_norm == 0:
        raise ValueError("Cartesian mode norm is not numerically representable")

    num, exp = math.frexp(sqrt_n)
    for f in (lat_scale, cart_scale, cart_norm):
        m, e = math.frexp(f)
        num /= m
        exp -= e
    try:
        scale = math.ldexp(num, exp)
    except OverflowError as exc:
        raise ValueError("Normalized mode is not numerically representable") from exc
    if not math.isfinite(scale) or scale == 0:
        raise ValueError("Normalized mode is not numerically representable")
    with np.errstate(under="ignore"):
        scaled = unit * scale
        cart_at_unit = cart_unit * (sqrt_n / cart_norm)
    require_normal(scaled, unit != 0)
    require_normal(cart_at_unit, cart_unit != 0)
    bound = 1.0 / max(math.hypot(*row) for row in cart_at_unit)
    if not math.isfinite(bound) or bound == 0:
        raise ValueError("Displacement amplitude bound is not numerically representable")
    return scaled, bound


def render_topas(spec: SubgroupExportSpec) -> str:
    """TOPAS.STR：官网 distortion-mode 精修输入（见手册 #topas）。"""
    from backend.utils.parent_header import format_fixed_coord  # noqa: PLC0415
    from .isodistort_cif import _parent_to_child_transform, _validated_subgroup_sites  # noqa: PLC0415

    spec.assert_displacive_export_ready()
    spec.require_ordered_sites("TOPAS")
    sg = spec.subgroup
    _, sc, subgroup_sites, _ = _validated_subgroup_sites(spec, spec.structure)
    lat = resolve_strained_export_structure(spec).lattice if spec.strain_data is not None else sc.lattice
    try:
        sg_id = spec.displacive_data.subgroup_identity if spec.displacive_data is not None and spec.displacive_data.subgroup_identity.context_kind == "exact_fixed_space" else None
        transform = _parent_to_child_transform(sg, np.zeros(3), subgroup_identity=sg_id) or "a,b,c;0,0,0"
    except Exception:  # noqa: BLE001
        transform = "a,b,c;0,0,0"
    hm = (sg.space_group_symbol or str(sg.space_group_number or "")).strip()
    n_c = _centering_multiplicity(hm)
    lines = [
        "'Topas .str file generated by ISODISTORT",
        "'Remember to add the appropriate peak shape line when passing this into an input file", "",
        "\tstr", f"\t\t'{hm} ", f"\t\tspace_group {sg.space_group_number} 'transformPp {transform}",
        f"\t\ta  {lat.a:10.5f}", f"\t\tb  {lat.b:10.5f}", f"\t\tc  {lat.c:10.5f}",
        f"\t\tal {lat.alpha:10.5f}", f"\t\tbe {lat.beta:10.5f}", f"\t\tga {lat.gamma:10.5f}",
        "\t\tscale @ 0.00001", "", "'{{{mode definitions",
    ]
    mode_items = list((spec.mode_displacements_sc or {}).items())
    auth_modes = {r.key: r for r in spec.displacive_data.modes()} if spec.displacive_data is not None else {}
    unique, tags = [int(s["index"]) for s in subgroup_sites], [str(s["label"]) for s in subgroup_sites]
    scaled_modes: list[np.ndarray] = []
    if not mode_items:
        lines.append("\t\t' (no displacive modes available for this subgroup)")
        if spec.note:
            lines.append(f"\t\t' note: {spec.note}")
    else:
        for n, (label, disp) in enumerate(mode_items, start=1):
            pretty = compact_mode_label((spec.mode_labels or {}).get(label, label), topas_space_before_ir=True)
            if (auth := auth_modes.get(label)) is None:
                amp = float((spec.amplitudes or {}).get(label, 0.0))
                scaled, bound = cart_normalized_mode_matrix(np.asarray(disp, dtype=float), lat.matrix, centering_mult=n_c)
            else:
                amp, scaled, bound = auth.amplitude_as_angstrom, auth.normalized_fractional_per_angstrom, auth.max_amplitude_angstrom
            scaled_modes.append(scaled)
            lines.append(f"\t\tprm  !a{n:<4d} {amp:10.5f} min  -{bound:.2f} max  {bound:.2f} '{pretty}")
    lines.extend(["", "'}}}", "", "'{{{mode-amplitude to delta transformation"])
    deltas: dict[tuple[str, str], list[str]] = {}
    for n, scaled in enumerate(scaled_modes, start=1):
        for tag, idx in zip(tags, unique, strict=True):
            if idx < scaled.shape[0]:
                for axis, comp in zip(("x", "y", "z"), scaled[idx], strict=True):
                    if abs(float(comp)) >= 1e-8:
                        deltas.setdefault((tag, axis), []).append(f"{'+' if float(comp) >= 0 else '-'}  {abs(float(comp)):.5f}*a{n}")
    lines.extend(f"\t\tprm  {tag}_d{axis}   = {' '.join(terms)};:  0.00000" for (tag, axis), terms in deltas.items())
    lines.extend(["", "'}}}", "", "'{{{distorted parameters"])
    for tag, idx in zip(tags, unique, strict=True):
        for axis, val in zip(("x", "y", "z"), (float(c) for c in sc[idx].frac_coords), strict=True):
            if (tag, axis) in deltas:
                lines.append(f"\t\tprm  {tag}_{axis}    =    {val:.5f} + {tag}_d{axis};:  {val:.5f}")
            else:
                fixed = format_fixed_coord(val)
                rhs = fixed if (re.fullmatch(r"-?\d+", fixed) or "/" in fixed) else f"{val:.6f}"
                lines.append(f"\t\tprm !{tag}_{axis}    = {rhs};:  {val:.5f}")
    lines.extend(f"\t\tprm !{tag}_occ  = 1;:  1.00000" for tag in tags)
    lines.extend(["'}}}", "", "'{{{mode-dependent sites"])
    for tag, idx in zip(tags, unique, strict=True):
        el = re.sub(r"[^A-Za-z]", "", sc[idx].species_string) or "X"
        lines.append(f"\t\tsite {tag}    num_posns  0  x = {tag}_x;:0    y = {tag}_y;:0    z = {tag}_z;:0    occ {el:<5s} = {tag}_occ;:0 beq 0.0")
    lines.extend([
        "\t\t'site origin   num_posns  0  x  0.00000      y  0.00000      z  0.00000      occ D  0",
        "'}}}", "", "'{{{difference restraints for interconnected rigid bodies", "'}}}", "", "",
    ])
    return "\n".join(lines)


def render_format(fmt: str, spec: SubgroupExportSpec) -> bytes:
    if fmt == FORMAT_CIF:
        return render_cif(spec.cif_structure or spec.structure, spec).encode("utf-8")
    if fmt == FORMAT_ISOVIZ:
        return render_isoviz(spec).encode("utf-8")
    if fmt == FORMAT_MODES:
        return _complete_modes_html(spec).encode("utf-8")
    if fmt == FORMAT_TOPAS:
        return render_topas(spec).encode("utf-8")
    raise ValueError(f"未知格式: {fmt}")


def render_subgroup_files(spec: SubgroupExportSpec, formats: Sequence[str]) -> tuple[tuple[str, bytes], ...]:
    folder = spec.folder_name or subgroup_label(spec.subgroup)
    names = [format_filename(folder, fmt) for fmt in formats]
    if len({n.casefold() for n in names}) != len(names):
        raise ValueError("导出格式产生了重复文件名")
    from .isodistort_cif import _SITES_CACHE_STACK

    _SITES_CACHE_STACK.append({})
    try:
        return tuple((name, render_format(fmt, spec)) for name, fmt in zip(names, formats, strict=True))
    finally:
        _SITES_CACHE_STACK.pop()


def write_rendered_subgroup_files(dest_dir: Path, rendered: Sequence[tuple[str, bytes]]) -> list[Path]:
    entries = tuple((str(n), bytes(p)) for n, p in rendered)
    names = [n for n, _ in entries]
    if any(Path(n).name != n for n in names):
        raise ValueError("导出文件名必须是单个安全路径组件")
    if len({n.casefold() for n in names}) != len(names):
        raise ValueError("导出格式产生了重复文件名")
    if dest_dir.exists() or dest_dir.is_symlink():
        raise FileExistsError(f"目标目录已存在: {dest_dir}")
    dest_dir.parent.mkdir(parents=True, exist_ok=True)
    if dest_dir.exists() or dest_dir.is_symlink():
        raise FileExistsError(f"目标目录已存在: {dest_dir}")
    with tempfile.TemporaryDirectory(prefix=".isodistort-export-", dir=dest_dir.parent) as tmp:
        tmp_dir = Path(tmp)
        for name, payload in entries:
            (tmp_dir / name).write_bytes(payload)
        if dest_dir.exists() or dest_dir.is_symlink():
            raise FileExistsError(f"目标目录已存在: {dest_dir}")
        tmp_dir.rename(dest_dir)
    return [dest_dir / n for n in names]


def write_subgroup_files(dest_dir: Path, spec: SubgroupExportSpec, formats: Sequence[str]) -> list[Path]:
    return write_rendered_subgroup_files(dest_dir, render_subgroup_files(spec, formats))


def build_export_zip(
    specs: Iterable[SubgroupExportSpec],
    formats: Sequence[str],
    wrapping: str | None = None,
    *,
    rendered_batch: Sequence[tuple[SubgroupExportSpec, Sequence[tuple[str, bytes]]]] | None = None,
    root_payloads: Sequence[tuple[str, bytes]] = (),
) -> bytes:
    wrap = safe_name(wrapping) if wrapping else ""
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
        used_paths: set[str] = set()

        def add_member(folder: str | None, filename: str, payload: bytes, kind: str = "ZIP filename") -> None:
            name = str(filename)
            if not name or Path(name).name != name:
                raise ValueError(f"{kind} must be one safe component: {name!r}")
            parts = [p for p in (wrap, folder, name) if p]
            arcname = "/".join(parts)
            if arcname.casefold() in used_paths:
                raise ValueError(f"duplicate ZIP member: {arcname!r}")
            used_paths.add(arcname.casefold())
            zf.writestr(arcname, bytes(payload))

        if rendered_batch is not None:
            expected_specs, entries = list(specs), list(rendered_batch)
            if len(entries) != len(expected_specs) or any(rs is not exp for exp, (rs, _) in zip(expected_specs, entries, strict=True)):
                raise ValueError("pre-rendered ZIP payloads do not match the export specs")
            used_folders: set[str] = set()
            for spec, payloads in entries:
                folder = str(spec.folder_name or folder_label_for_subgroup(spec.subgroup))
                if not folder or Path(folder).name != folder:
                    raise ValueError(f"ZIP candidate folder must be one safe component: {folder!r}")
                if folder.casefold() in used_folders:
                    raise ValueError(f"duplicate ZIP candidate folder: {folder!r}")
                used_folders.add(folder.casefold())
                for filename, payload in payloads:
                    add_member(folder, filename, payload)
        else:
            used: set[str] = set()
            for spec in specs:
                folder = _deduplicate_folder_name(spec.folder_name or folder_label_for_subgroup(spec.subgroup), spec.subgroup, used)
                spec.folder_name = folder
                for fmt in formats:
                    add_member(folder, format_filename(folder, fmt), render_format(fmt, spec))
        for filename, payload in root_payloads:
            add_member(None, filename, payload, kind="ZIP root filename")
    return buf.getvalue()
