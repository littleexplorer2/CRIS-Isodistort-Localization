"""Child-fixed displacive modes and (3+d) commensurate lock-ins."""

from __future__ import annotations

import math
import re
import warnings
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from fractions import Fraction
from functools import lru_cache
from itertools import product

import numpy as np
from pymatgen.core import Lattice, Structure
from pymatgen.core.operations import SymmOp
from pymatgen.symmetry.groups import SpaceGroup

from backend.input_cif import build_supercell, map_supercell_sites, site_composition_key
from backend.models.iso_mode_models import (
    ModeIdentity,
    ModeSubspaceValidation,
    validate_cartesian_subspaces,
    validate_microscopic_mode_source,
)
from backend.models.phase_path import validate_modulation_count
from backend.tables.kpoints_official import KPOINT_OFFICIAL, official_kparams_to_iso, official_special_k_coords
from backend.utils.config_loader import get_config
from backend.utils.exceptions import IsodistortError
from backend.utils.k_lattice import k_compatible_with_supercell, param_value_candidates
from backend.utils.lattice import (
    as_wavevector_fraction,
    centering_primitive_matrix,
    determinant,
    inverse,
    is_integral,
    multiply,
    rational_matrix,
    rational_vector,
    wavevector_translation_phases,
)
from backend.utils.opd_format import k_star_fraction_vectors
from backend.utils.schoenflies import hm_symbol
from backend.wrappers.iso_wrapper import (
    BushMode,
    DistortionMode,
    MicroscopicDomainExtensionEvidence,
    SubgroupInfo,
    _component_label,
    microscopic_bush_column_digest,
    microscopic_bush_row_digest,
    microscopic_bush_source_float_column_digest,
    microscopic_extension_digest,
    microscopic_source_basis_digest,
)
from backend.wrappers.smodes_wrapper import SmodesAtom, SmodesModeBlock, SmodesWrapper

_AFFINE_TERM_RE = re.compile(
    r"(?P<sign>[+-]?)(?:(?:(?P<coefficient>\d+(?:/\d+)?)?\*?(?P<variable>[xyz])(?:/(?P<divisor>\d+))?)|(?P<constant>\d+(?:/\d+)?))"
)

_AffineCoordinate = tuple[Fraction, Fraction, Fraction, Fraction]
_SymbolicPointKey = tuple[_AffineCoordinate, _AffineCoordinate, _AffineCoordinate]
_IntegerTranslation = tuple[int, int, int]
_SymbolicPointTransport = tuple[_SymbolicPointKey, _IntegerTranslation]


@dataclass
class ParametricModeResult:
    modes: list[DistortionMode]
    supercell_displacements: dict[str, np.ndarray]
    labels: dict[str, str]
    nmod: int
    note: str = ""


@dataclass(frozen=True)
class _SymbolicSubspaceProof:
    validation: ModeSubspaceValidation
    comparison_domain_kind: str = ""
    reference_points: tuple[_SymbolicPointKey, ...] = ()
    comparison_points: tuple[_SymbolicPointKey, ...] = ()
    reference_full: tuple[np.ndarray, ...] = ()
    reference_comparison: tuple[np.ndarray, ...] = ()
    candidate_comparison: tuple[np.ndarray, ...] = ()
    transports: tuple[_SymbolicPointTransport, ...] = ()
    ordered_reference_basis_digest: str = ""
    ordered_candidate_binding_digest: str = ""


@dataclass
class _KCandidate:
    label: str
    coords: np.ndarray
    params: list[str] | None
    coord_tokens: tuple[str, ...]
    active_coords: np.ndarray | None = None
    arm_rotation: np.ndarray | None = None


def _with_unresolved_identity_reason(result: ParametricModeResult, reason: str) -> ParametricModeResult:
    updated = [
        replace(m, mode_identity=replace(m.mode_identity, source="unresolved", status="unresolved", reason=str(reason)))
        if m.mode_identity is not None and m.mode_identity.status != "verified" else replace(m)
        for m in result.modes
    ]
    return replace(result, modes=updated, note=str(reason))


def _parametric_microscopic_query_context(parent_sg: int, subgroup: SubgroupInfo, primary_iso_parameters: Sequence[str] | None) -> str:
    kc = ",".join(str(v) for v in subgroup.k_coordinates)
    kv = ",".join(str(v) for v in (primary_iso_parameters or ()))
    return f"parent_SG={int(parent_sg)}; k=({kc}); KVALUE=({kv}); IR={subgroup.irrep_label or '<missing>'}; direction_selector={str(subgroup.opd_dir_raw or '').strip() or '<unresolved>'}"


def _wyckoff_orbit_id(site: dict, ordinal: int = 0) -> str:
    if ident := str(site.get("orbit_id") or "").strip():
        return ident
    let = str(site.get("wyckoff_letter") or site.get("letter") or "")
    sp = str(site.get("species") or site.get("element") or "")
    idx = ",".join(str(int(v)) for v in (site.get("equivalent_indices") or ()))
    return f"legacy:{let}:{sp}:{site.get('representative_index', ordinal)}:{idx}"


def _orbit_key_token(orbit_id: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.+-]+", "-", str(orbit_id)).strip("-") or "orbit"


def _instantiate_bush_modes_by_orbit(
    modes: Sequence[DistortionMode], wyckoff_sites: Sequence[dict], requested_letters: Sequence[str], requested_orbit_ids: Sequence[str] | None = None,
) -> list[DistortionMode]:
    req = {str(v) for v in requested_letters if str(v)}
    req_oseq = [str(v) for v in (requested_orbit_ids or ()) if str(v)]
    req_orbits = set(req_oseq)
    if len(req_orbits) != len(req_oseq):
        raise ValueError("requested physical orbit identities contain duplicates")
    all_req = [(i, s) for i, s in enumerate(wyckoff_sites) if str(s.get("wyckoff_letter") or s.get("letter") or "") in req]
    all_oids = [_wyckoff_orbit_id(s, i) for i, s in all_req]
    if len(set(all_oids)) != len(all_oids):
        raise ValueError("physical Wyckoff orbit identities are not unique")
    if req_orbits and not req_orbits.issubset(set(all_oids)):
        raise ValueError("requested physical Wyckoff orbit metadata is missing: " + ", ".join(sorted(req_orbits - set(all_oids))))
    if not wyckoff_sites:
        return [
            replace(m, site_irrep="", mode_identity=None if m.mode_identity is None else replace(
                m.mode_identity, site_irrep=None, copy_index=None, component_index=None, component_label=None,
                source="unresolved", status="unresolved", reason="physical_orbit_metadata_unavailable",
            ))
            for m in modes
        ]
    entries = [(i, s) for i, s in all_req if not req_orbits or _wyckoff_orbit_id(s, i) in req_orbits]
    if not entries:
        if modes:
            raise ValueError("no requested physical Wyckoff orbit can receive the modes")
        return []
    lcounts: dict[str, int] = {}
    for s in wyckoff_sites:
        lt = str(s.get("wyckoff_letter") or s.get("letter") or "")
        lcounts[lt] = lcounts.get(lt, 0) + 1
    by_letter: dict[str, list[tuple[int, dict]]] = {}
    for i, s in entries:
        by_letter.setdefault(str(s.get("wyckoff_letter") or s.get("letter") or ""), []).append((i, s))

    expanded: list[DistortionMode] = []
    for mode in modes:
        lt = str(mode.wyckoff_site or "")
        matches = by_letter.get(lt) or []
        if not matches:
            raise ValueError(f"mode Wyckoff letter {lt!r} has no physical orbit metadata")
        repeated = lcounts.get(lt, 0) > 1
        for i, s in matches:
            oid = _wyckoff_orbit_id(s, i)
            key = str(mode.amplitude_key or mode.irrep_label)
            if repeated:
                marker, repl = f"__{lt}__", f"__{lt}@{_orbit_key_token(oid)}__"
                key = key.replace(marker, repl, 1) if marker in key else f"{key}__{repl.strip('_')}"
            ident = getattr(mode, "mode_identity", None)
            expanded.append(replace(mode, amplitude_key=key, wyckoff_orbit_id=oid, mode_identity=None if ident is None else replace(ident, orbit_id=oid)))
    return expanded


def _ordered_symbolic_basis_digest(points: Sequence[_SymbolicPointKey], arrays: Sequence[np.ndarray]) -> str:
    return microscopic_extension_digest({"points": tuple(points), "arrays": tuple(np.asarray(a, dtype=float).tolist() for a in arrays)})


def _ordered_candidate_binding_digest(modes: Sequence[DistortionMode]) -> str:
    payload: list[dict[str, object]] = []
    for m in modes:
        ident, prov = m.mode_identity, m.microscopic_provenance
        if ident is None or prov is None:
            raise ValueError("proof_candidate_identity_or_provenance_missing")
        if (ident.component_index != prov.source_column_index or ident.global_irrep != prov.query_irrep_label
                or ident.global_irrep != prov.source_global_irrep or ident.wyckoff_letter != prov.source_wyckoff_letter
                or ident.site_irrep != prov.source_site_irrep):
            raise ValueError("proof_candidate_identity_provenance_mismatch")
        if microscopic_bush_row_digest(m.bush_modes) != prov.exact_row_digest:
            raise ValueError("proof_candidate_source_row_digest_mismatch")
        if microscopic_bush_source_float_column_digest(m.bush_modes) != prov.source_float_column_digest:
            raise ValueError("proof_candidate_source_vector_digest_mismatch")
        payload.append({
            "source_order_key": prov.source_order_key, "exact_source_token": prov.exact_source_token,
            "identity_token": ident.stable_token, "exact_row_digest": prov.exact_row_digest,
            "exact_vector_digest": prov.exact_vector_digest, "source_float_column_digest": prov.source_float_column_digest,
        })
    return microscopic_extension_digest(payload)


def _parse_affine_coordinate(expression: str) -> _AffineCoordinate:
    compact = re.sub(r"\s+", "", str(expression))
    if not compact:
        raise ValueError("empty symbolic coordinate")
    coeffs = {"x": Fraction(0), "y": Fraction(0), "z": Fraction(0)}
    const, off = Fraction(0), 0
    while off < len(compact):
        m = _AFFINE_TERM_RE.match(compact, off)
        if m is None:
            raise ValueError(f"unsupported affine coordinate {expression!r}")
        sgn = -1 if m.group("sign") == "-" else 1
        if (var := m.group("variable")) is None:
            const += sgn * Fraction(m.group("constant"))
        else:
            c = Fraction(m.group("coefficient") or 1)
            if m.group("divisor"):
                c /= int(m.group("divisor"))
            coeffs[var] += sgn * c
        off = m.end()
    return (coeffs["x"], coeffs["y"], coeffs["z"], const)


def _symbolic_point_key(bush: BushMode) -> _SymbolicPointKey:
    raw = tuple(str(v) for v in bush.point_raw)
    if len(raw) != 3 or not all(v.strip() for v in raw):
        raise ValueError("mode row lacks a complete symbolic representative point")
    return tuple(_parse_affine_coordinate(v) for v in raw)  # type: ignore[return-value]


def _point_mod_integer_key(point: _SymbolicPointKey) -> _SymbolicPointKey:
    return tuple((x, y, z, c % 1) for x, y, z, c in point)  # type: ignore[return-value]


def _integer_point_translation(reference: _SymbolicPointKey, candidate: _SymbolicPointKey) -> _IntegerTranslation:
    tr = []
    for rc, cc in zip(reference, candidate, strict=True):
        if rc[:3] != cc[:3]:
            raise ValueError("symbolic points have different affine parameters")
        d = cc[3] - rc[3]
        if d.denominator != 1:
            raise ValueError("symbolic points do not differ by an integer translation")
        tr.append(int(d))
    return tuple(tr)  # type: ignore[return-value]


def _exact_mode_k_identity(mode: DistortionMode) -> tuple[int, tuple[Fraction, Fraction, Fraction]]:
    ident = mode.mode_identity
    psg = int(ident.parent_sg) if ident is not None else 0
    raw = tuple(ident.k_coordinates) if ident is not None and ident.k_coordinates else tuple(t.strip() for t in str(mode.k_coords_label or "").split(",") if t.strip())
    if psg <= 0 or len(raw) != 3:
        raise ValueError("mode lacks one exact parent-SG/k identity")
    try:
        return psg, tuple(Fraction(str(t).strip()) for t in raw)  # type: ignore[return-value]
    except (ValueError, ZeroDivisionError) as exc:
        raise ValueError("mode k coordinates are not exact rational numbers") from exc


def _common_exact_k_identity(candidate_modes: Sequence[DistortionMode]) -> tuple[int, tuple[Fraction, Fraction, Fraction]]:
    ids = [_exact_mode_k_identity(m) for m in candidate_modes]
    if not ids or any(x != ids[0] for x in ids[1:]):
        raise ValueError("mode columns do not share one exact parent-SG/k identity")
    return ids[0]


def _proven_real_transport_phase(translation: _IntegerTranslation, *, parent_sg: int, k_coordinates: tuple[Fraction, Fraction, Fraction]) -> int:
    if not any(translation) or _is_parent_gamma_wavevector(k_coordinates, parent_sg):
        return 1
    phases: set[int] = set()
    for arm in k_star_fraction_vectors(k_coordinates, parent_sg):
        exp = sum(c * s for c, s in zip(arm, translation, strict=True)) % 1
        if exp == 0:
            phases.add(1)
        elif exp == Fraction(1, 2):
            phases.add(-1)
        else:
            raise ValueError("non-Gamma integer translation lacks component-to-star-arm phase evidence")
    if len(phases) != 1:
        raise ValueError("non-Gamma integer translation lacks component-to-star-arm phase evidence")
    return next(iter(phases))


def _mode_point_rows(mode: DistortionMode) -> dict[_SymbolicPointKey, np.ndarray]:
    rows: dict[_SymbolicPointKey, np.ndarray] = {}
    for b in mode.bush_modes:
        pt = _symbolic_point_key(b)
        if pt in rows:
            raise ValueError("mode contains a duplicate symbolic representative point")
        if len(b.displacements) != 1:
            raise ValueError("mode columns must be split before subspace validation")
        vec = np.asarray(b.displacements[0], dtype=float)
        if vec.shape != (3,) or not np.all(np.isfinite(vec)):
            raise ValueError("mode displacement must be one finite 3-vector")
        rows[pt] = vec
    if not rows:
        raise ValueError("mode contains no symbolic representative points")
    return rows


def _common_point_rows(modes: Sequence[DistortionMode]) -> tuple[list[_SymbolicPointKey], list[dict[_SymbolicPointKey, np.ndarray]]]:
    rmaps = [_mode_point_rows(m) for m in modes]
    if not rmaps:
        return [], []
    pts = set(rmaps[0])
    if any(set(r) != pts for r in rmaps[1:]):
        raise ValueError("mode columns do not share one symbolic point domain")
    return sorted(pts), rmaps


def _symbolic_mode_arrays(modes: Sequence[DistortionMode], point_order: Sequence[_SymbolicPointKey]) -> list[np.ndarray]:
    out = []
    for m in modes:
        rows = _mode_point_rows(m)
        if any(p not in rows for p in point_order):
            raise ValueError("mode point is absent from the requested symbolic domain")
        out.append(np.asarray([rows[p] for p in point_order], dtype=float))
    return out


def _match_candidate_points_to_reference(
    reference_points: Sequence[_SymbolicPointKey], reference_rows: Sequence[dict[_SymbolicPointKey, np.ndarray]],
    candidate_points: Sequence[_SymbolicPointKey], *, parent_sg: int, k_coordinates: tuple[Fraction, Fraction, Fraction],
) -> list[_SymbolicPointTransport]:
    by_mod: dict[_SymbolicPointKey, list[_SymbolicPointKey]] = {}
    for p in reference_points:
        by_mod.setdefault(_point_mod_integer_key(p), []).append(p)
    edges: dict[int, tuple[_SymbolicPointKey, ...]] = {}
    transports: dict[tuple[int, _SymbolicPointKey], _IntegerTranslation] = {}
    for ci, pt in enumerate(candidate_points):
        choices = [pt] if pt in reference_points else sorted(by_mod.get(_point_mod_integer_key(pt), []))
        if not choices:
            raise ValueError("candidate point is absent from the BUSH point domain")
        trows: list[tuple[_SymbolicPointKey, int]] = []
        for ch in choices:
            tr = _integer_point_translation(ch, pt)
            try:
                ph = _proven_real_transport_phase(tr, parent_sg=parent_sg, k_coordinates=k_coordinates)
            except ValueError:
                continue
            trows.append((ch, ph))
            transports[(ci, ch)] = tr
        if not trows:
            raise ValueError("non-Gamma integer translation lacks component-to-star-arm phase evidence")
        fc, fp = trows[0]
        if any(not np.array_equal(fp * r[fc], op * r[oc]) for oc, op in trows[1:] for r in reference_rows):
            raise ValueError("integer-translation point match has an unresolved phase")
        edges[ci] = tuple(ch for ch, _ in trows)

    owner: dict[_SymbolicPointKey, int] = {}
    assign: dict[int, _SymbolicPointKey] = {}

    def _aug(ci: int, seen: set[_SymbolicPointKey]) -> bool:
        for ch in edges[ci]:
            if ch in seen:
                continue
            seen.add(ch)
            inc = owner.get(ch)
            if inc is None or _aug(inc, seen):
                owner[ch], assign[ci] = ci, ch
                return True
        return False

    for ci in sorted(range(len(candidate_points)), key=lambda i: (len(edges[i]), candidate_points[i])):
        if not _aug(ci, set()):
            raise ValueError("candidate points map non-injectively onto the BUSH domain")
    return [(assign[i], transports[(i, assign[i])]) for i in range(len(candidate_points))]


def _transported_symbolic_mode_arrays(
    modes: Sequence[DistortionMode], transports: Sequence[_SymbolicPointTransport], *, parent_sg: int, k_coordinates: tuple[Fraction, Fraction, Fraction],
) -> list[np.ndarray]:
    out = []
    for m in modes:
        rows = _mode_point_rows(m)
        trows = []
        for pt, tr in transports:
            if pt not in rows:
                raise ValueError("mode point is absent from the transported domain")
            trows.append(_proven_real_transport_phase(tr, parent_sg=parent_sg, k_coordinates=k_coordinates) * rows[pt])
        out.append(np.asarray(trows, dtype=float))
    return out


def _symbolic_subspace_proof(reference_modes: Sequence[DistortionMode], candidate_modes: Sequence[DistortionMode], lattice: np.ndarray) -> _SymbolicSubspaceProof:
    ref_pts, ref_rows = _common_point_rows(reference_modes)
    cand_pts, _ = _common_point_rows(candidate_modes)
    if not ref_pts or not cand_pts:
        return _SymbolicSubspaceProof(ModeSubspaceValidation(False, 0, 0, 0.0, "empty_point_domain"))
    psg, kcoords = _common_exact_k_identity(candidate_modes)
    ref_full, cand_arr = _symbolic_mode_arrays(reference_modes, ref_pts), _symbolic_mode_arrays(candidate_modes, cand_pts)
    full_rk = validate_cartesian_subspaces(ref_full, ref_full, lattice).reference_rank
    if full_rk != len(reference_modes):
        return _SymbolicSubspaceProof(ModeSubspaceValidation(False, full_rk, 0, 0.0, "reference_columns_not_independent"))
    cand_rk = validate_cartesian_subspaces(cand_arr, cand_arr, lattice).reference_rank
    if cand_rk != len(candidate_modes):
        return _SymbolicSubspaceProof(ModeSubspaceValidation(False, full_rk, cand_rk, 0.0, "candidate_columns_not_independent"))
    if len(reference_modes) != len(candidate_modes):
        return _SymbolicSubspaceProof(ModeSubspaceValidation(False, full_rk, cand_rk, 0.0, "rank_mismatch"))
    ref_dig, cand_dig = _ordered_symbolic_basis_digest(ref_pts, ref_full), _ordered_candidate_binding_digest(candidate_modes)

    # A full-rank intersection determines a change of basis, but cannot
    # certify any other supplied row. Transport every non-identical point.
    if set(cand_pts).issubset(ref_pts):
        rc = _symbolic_mode_arrays(reference_modes, cand_pts)
        return _SymbolicSubspaceProof(
            validate_cartesian_subspaces(rc, cand_arr, lattice), "exact_common_points", tuple(ref_pts), tuple(cand_pts),
            tuple(ref_full), tuple(rc), tuple(cand_arr), tuple((p, (0, 0, 0)) for p in cand_pts), ref_dig, cand_dig,
        )

    matched = _match_candidate_points_to_reference(ref_pts, ref_rows, cand_pts, parent_sg=psg, k_coordinates=kcoords)
    ref_rest = _transported_symbolic_mode_arrays(reference_modes, matched, parent_sg=psg, k_coordinates=kcoords)
    if validate_cartesian_subspaces(ref_rest, ref_rest, lattice).reference_rank != full_rk:
        return _SymbolicSubspaceProof(ModeSubspaceValidation(False, full_rk, cand_rk, 0.0, "candidate_point_domain_loses_reference_rank"))
    return _SymbolicSubspaceProof(
        validate_cartesian_subspaces(ref_rest, cand_arr, lattice), "phase_proven_transported_points", tuple(ref_pts),
        tuple(cand_pts), tuple(ref_full), tuple(ref_rest), tuple(cand_arr), tuple(matched), ref_dig, cand_dig,
    )


def validate_symbolic_mode_subspaces(reference_modes: Sequence[DistortionMode], candidate_modes: Sequence[DistortionMode], lattice: np.ndarray) -> ModeSubspaceValidation:
    return _symbolic_subspace_proof(reference_modes, candidate_modes, lattice).validation


def _cartesian_column_matrix(arrays: Sequence[np.ndarray], lattice: np.ndarray) -> np.ndarray:
    lat = np.asarray(lattice, dtype=float)
    if lat.shape != (3, 3) or not np.all(np.isfinite(lat)):
        raise ValueError("domain extension requires one finite 3x3 lattice")
    vecs, rcnt = [], None
    for it in arrays:
        arr = np.asarray(it, dtype=float)
        if arr.ndim != 2 or arr.shape[1] != 3 or not np.all(np.isfinite(arr)):
            raise ValueError("domain-extension modes must be finite (n_points, 3) arrays")
        if rcnt is None:
            rcnt = int(arr.shape[0])
        elif int(arr.shape[0]) != rcnt:
            raise ValueError("domain-extension modes do not share one point domain")
        vecs.append((arr @ lat).reshape(-1))
    return np.column_stack(vecs) if vecs else np.zeros((0, 0), dtype=float)


def _matrix_rank_condition(matrix: np.ndarray, expected_rank: int, *, rtol: float, atol: float, subject: str) -> tuple[float, float]:
    mat = np.asarray(matrix, dtype=float)
    sv = np.linalg.svd(mat, compute_uv=False)
    largest, eps = (float(sv[0]) if sv.size else 0.0), np.finfo(float).eps
    thresh = max(float(atol), float(rtol) * largest)
    if int(np.count_nonzero(sv > eps * max(mat.shape, default=1) * largest)) != expected_rank or sv.size < expected_rank:
        raise ValueError(f"{subject}_rank_loss")
    smallest = float(sv[expected_rank - 1])
    cond = largest / smallest
    if not np.isfinite(cond) or cond > 1.0 / max(float(rtol), eps) or smallest <= thresh:
        raise ValueError(f"{subject}_ill_conditioned")
    return cond, thresh


def _extend_microscopic_modes_to_reference_domain(
    reference_modes: Sequence[DistortionMode], candidate_modes: Sequence[DistortionMode], lattice: np.ndarray,
    proof: _SymbolicSubspaceProof, *, rtol: float = 1e-8, atol_angstrom: float = 1e-10,
) -> list[DistortionMode]:
    if not proof.validation.matched:
        raise ValueError("subspace_not_matched")
    if any(m.microscopic_domain_extension is not None for m in candidate_modes):
        raise ValueError("source_column_already_extended")
    if not proof.ordered_candidate_binding_digest or _ordered_candidate_binding_digest(candidate_modes) != proof.ordered_candidate_binding_digest:
        raise ValueError("proof_candidate_binding_mismatch")
    if (not proof.ordered_reference_basis_digest
            or _ordered_symbolic_basis_digest(proof.reference_points, proof.reference_full) != proof.ordered_reference_basis_digest
            or _ordered_symbolic_basis_digest(proof.reference_points, _symbolic_mode_arrays(reference_modes, proof.reference_points)) != proof.ordered_reference_basis_digest):
        raise ValueError("proof_reference_basis_mismatch")
    cand_pts, _ = _common_point_rows(candidate_modes)
    if len(cand_pts) == len(proof.reference_points) and set(cand_pts) == set(proof.reference_points):
        return list(candidate_modes)

    mc = len(candidate_modes)
    if mc <= 0 or len(reference_modes) != mc:
        raise ValueError("mode_count_mismatch")
    if len(proof.reference_comparison) != mc or len(proof.candidate_comparison) != mc or len(proof.reference_full) != mc:
        raise ValueError("comparison_basis_width_mismatch")

    ref_c, can_c = _cartesian_column_matrix(proof.reference_comparison, lattice), _cartesian_column_matrix(proof.candidate_comparison, lattice)
    ref_cond, _ = _matrix_rank_condition(ref_c, mc, rtol=rtol, atol=atol_angstrom, subject="reference_common")
    can_cond, _ = _matrix_rank_condition(can_c, mc, rtol=rtol, atol=atol_angstrom, subject="canonical_common")
    cob, _, solved_rk, _ = np.linalg.lstsq(ref_c, can_c, rcond=None)
    if solved_rk != mc or cob.shape != (mc, mc):
        raise ValueError("change_of_basis_not_unique")
    cob_cond, _ = _matrix_rank_condition(cob, mc, rtol=rtol, atol=np.finfo(float).eps, subject="change_of_basis")
    rec_c = ref_c @ cob
    c_res = float(np.linalg.norm(rec_c - can_c))
    c_tol = float(atol_angstrom + rtol * max(float(np.linalg.norm(rec_c)), float(np.linalg.norm(can_c))))
    if not np.isfinite(c_res) or c_res > c_tol:
        raise ValueError("change_of_basis_residual_exceeds_tolerance")

    ext_mat = np.column_stack([np.asarray(a, dtype=float).reshape(-1) for a in proof.reference_full]) @ cob
    if not np.all(np.isfinite(ext_mat)):
        raise ValueError("extended_basis_not_finite")
    n_pts = len(proof.reference_points)
    ext_arrs = tuple(ext_mat[:, c].reshape(n_pts, 3) for c in range(mc))
    if validate_cartesian_subspaces(ext_arrs, ext_arrs, lattice, rtol=rtol, atol=atol_angstrom).reference_rank != mc:
        raise ValueError("extended_basis_rank_loss")
    if not validate_cartesian_subspaces(proof.reference_full, ext_arrs, lattice, rtol=rtol, atol=atol_angstrom).matched:
        raise ValueError("extended_basis_subspace_mismatch")

    tmpls = {_symbolic_point_key(b): b for b in reference_modes[0].bush_modes}
    if set(tmpls) != set(proof.reference_points):
        raise ValueError("reference_point_template_mismatch")
    prelim = []
    for m, arr in zip(candidate_modes, ext_arrs, strict=True):
        bushes = [replace(tmpls[pt], irrep_label=m.irrep_label, opd_symbol=m.opd_symbol, wyckoff_letter=m.wyckoff_site, displacements=[[float(v) for v in arr[r]]]) for r, pt in enumerate(proof.reference_points)]
        prelim.append(replace(m, basis_vectors=[list(b.displacements[0]) for b in bushes], bush_modes=bushes, microscopic_domain_extension=None))

    psg, kcoords = _common_exact_k_identity(candidate_modes)
    if proof.comparison_domain_kind == "exact_common_points":
        ext_cmp = _symbolic_mode_arrays(prelim, proof.comparison_points)
    elif proof.comparison_domain_kind == "phase_proven_transported_points":
        ext_cmp = _transported_symbolic_mode_arrays(prelim, proof.transports, parent_sg=psg, k_coordinates=kcoords)
    else:
        raise ValueError("comparison_domain_unresolved")
    rest_ext = _cartesian_column_matrix(ext_cmp, lattice)
    r_res = float(np.linalg.norm(rest_ext - can_c))
    r_tol = float(atol_angstrom + rtol * max(float(np.linalg.norm(rest_ext)), float(np.linalg.norm(can_c))))
    if not np.isfinite(r_res) or r_res > r_tol:
        raise ValueError("extended_basis_restriction_mismatch")

    t_payload = tuple({"candidate_point": cp, "reference_point": rp, "integer_translation": tr, "proven_real_phase": _proven_real_transport_phase(tr, parent_sg=psg, k_coordinates=kcoords)}
                      for cp, (rp, tr) in zip(proof.comparison_points, proof.transports, strict=True))
    ref_dig = _ordered_symbolic_basis_digest(proof.reference_points, proof.reference_full)
    src_dig, cob_dig = microscopic_source_basis_digest(candidate_modes), microscopic_extension_digest(cob.tolist())
    cmp_dig, full_dig, tr_dig = microscopic_extension_digest(proof.comparison_points), microscopic_extension_digest(proof.reference_points), microscopic_extension_digest(t_payload)
    ext_col_digs = tuple(microscopic_bush_column_digest(m.bush_modes) for m in prelim)
    ext_bas_dig = microscopic_extension_digest({"full_point_digest": full_dig, "ordered_column_digests": ext_col_digs})
    max_res, res_tol, max_nres = max(c_res, r_res), max(c_tol, r_tol), max(c_res / c_tol, r_res / r_tol)
    max_cond = 1.0 / max(float(rtol), np.finfo(float).eps)
    out = []
    for col, m in enumerate(prelim):
        if m.microscopic_provenance is None:
            raise ValueError("canonical_source_provenance_missing")
        ev = MicroscopicDomainExtensionEvidence(
            "bush-domain-extension-v1", "verified_bush_domain_extension", proof.comparison_domain_kind,
            len(proof.comparison_points), len(proof.reference_points), mc, mc, col, cmp_dig, full_dig, tr_dig,
            ref_dig, src_dig, m.microscopic_provenance.exact_source_token, m.microscopic_provenance.source_order_key,
            cob_dig, ext_bas_dig, ext_col_digs[col], tuple(float(v) for v in cob[:, col]),
            ref_cond, can_cond, cob_cond, float(rtol), float(atol_angstrom), max_cond, max_res, res_tol, max_nres,
            "cartesian_frobenius_angstrom", "R_common@T=C_common;C_full=R_full@T",
        )
        out.append(replace(m, microscopic_domain_extension=ev))
    return out


def _ordered_microscopic_source_columns(modes: Sequence[DistortionMode]) -> tuple[list[DistortionMode], str | None]:
    if not modes:
        return [], "microscopic_source_columns_missing"
    provs = [m.microscopic_provenance for m in modes]
    if any(p is None for p in provs):
        return [], "microscopic_column_provenance_missing"
    res = [p for p in provs if p is not None]
    if any(p.query_order is None for p in res):
        return [], "microscopic_query_assignment_unresolved"
    if len({p.query_digest for p in res}) != 1:
        return [], "microscopic_query_provenance_mismatch"
    if len({p.stable_token for p in res}) != len(res):
        return [], "microscopic_source_column_not_unique"
    if len({(p.query_digest, p.source_block_order, p.source_column_index) for p in res}) != len(res):
        return [], "microscopic_source_position_not_unique"
    by_blk: dict[tuple[str, int], list] = {}
    for p in res:
        by_blk.setdefault((p.query_digest, p.source_block_order), []).append(p)
    for blk in by_blk.values():
        cnts = {p.source_block_column_count for p in blk}
        if len(cnts) != 1:
            return [], "microscopic_source_block_width_mismatch"
        if {p.source_column_index for p in blk} != set(range(next(iter(cnts)))):
            return [], "microscopic_source_block_column_missing"
    for m, p in zip(modes, res, strict=True):
        ident = m.mode_identity
        if ident is None:
            return [], "microscopic_identity_provenance_mismatch"
        if ident.status == "unresolved":
            return [], ident.reason or "microscopic_identity_unresolved"
        try:
            ek = tuple(Fraction(t) for t in ident.k_coordinates)
        except (ValueError, ZeroDivisionError):
            return [], "microscopic_k_identity_not_exact"
        if len(ek) != 3:
            return [], ident.reason or "microscopic_k_identity_unresolved"
        if (ident.component_index != p.source_column_index or ident.global_irrep != p.query_irrep_label
                or ident.global_irrep != p.source_global_irrep or ident.wyckoff_letter != p.source_wyckoff_letter
                or ident.site_irrep != p.source_site_irrep):
            return [], "microscopic_identity_provenance_mismatch"
    return sorted(modes, key=lambda m: m.microscopic_provenance.source_order_key), None  # type: ignore[union-attr]


def _unresolved_modes(modes: Sequence[DistortionMode], *, parent_sg: int, reason: str) -> list[DistortionMode]:
    return [
        replace(m, site_irrep="", microscopic_domain_extension=None, mode_identity=ModeIdentity.unresolved(
            parent_sg=parent_sg, global_irrep=m.irrep_label,
            k_coordinates=tuple(t for t in str(m.k_coords_label or "").split(",") if t != ""),
            wyckoff_letter=m.wyckoff_site, orbit_id=m.wyckoff_orbit_id, reason=reason,
        ))
        for m in modes
    ]


def _select_verified_microscopic_modes(
    parent: Structure, bush_modes: Sequence[DistortionMode], microscopic_modes: Sequence[DistortionMode], *, parent_sg: int,
) -> tuple[list[DistortionMode], dict[tuple[str, str], ModeSubspaceValidation]]:
    bg: dict[tuple[str, str], list[DistortionMode]] = {}
    mg: dict[tuple[str, str], list[DistortionMode]] = {}
    for m in bush_modes:
        bg.setdefault((m.irrep_label, m.wyckoff_site), []).append(m)
    for m in microscopic_modes:
        mg.setdefault((m.irrep_label, m.wyckoff_site), []).append(m)
    selected, diags = [], {}
    for key, ref in bg.items():
        cand = mg.get(key)
        if not cand:
            selected.extend(_unresolved_modes(ref, parent_sg=parent_sg, reason="iso_microscopic_block_missing"))
            continue
        cand, preason = _ordered_microscopic_source_columns(cand)
        if preason is not None:
            diags[key] = ModeSubspaceValidation(False, 0, 0, 0.0, preason)
            selected.extend(_unresolved_modes(ref, parent_sg=parent_sg, reason=preason))
            continue
        lat = np.asarray(parent.lattice.matrix, dtype=float)
        proof = None
        try:
            proof = _symbolic_subspace_proof(ref, cand, lat)
            val = proof.validation
        except (ValueError, np.linalg.LinAlgError):
            val = ModeSubspaceValidation(False, 0, 0, 0.0, "subspace_validation_error")
        diags[key] = val
        if not val.matched:
            selected.extend(_unresolved_modes(ref, parent_sg=parent_sg, reason=val.reason or "iso_bush_subspace_mismatch"))
            continue
        idents = [m.mode_identity for m in cand]
        ok_meta = all(i is not None and i.source == "iso_microscopic" and i.site_irrep and i.component_label and i.global_irrep == m.irrep_label and i.wyckoff_letter == m.wyckoff_site for m, i in zip(cand, idents, strict=True))
        toks = [i.stable_token for i in idents if i is not None]
        if not ok_meta or len(toks) != len(set(toks)):
            reason = "microscopic_identity_metadata_missing" if not ok_meta else "microscopic_identity_not_unique"
            diags[key] = replace(val, matched=False, reason=reason)
            selected.extend(_unresolved_modes(ref, parent_sg=parent_sg, reason=reason))
            continue
        if proof is None:
            raise RuntimeError("matched microscopic subspace lacks its proof")
        try:
            cand = _extend_microscopic_modes_to_reference_domain(ref, cand, lat, proof)
        except (ValueError, np.linalg.LinAlgError) as exc:
            reason = f"microscopic_domain_extension_failed:{exc}"
            diags[key] = replace(val, matched=False, reason=reason)
            selected.extend(_unresolved_modes(ref, parent_sg=parent_sg, reason=reason))
            continue
        selected.extend(replace(m, mode_identity=replace(i, status="verified", reason=None)) for m, i in zip(cand, idents, strict=True) if i is not None)
    return selected, diags


def _ordered_complete_microscopic_space(modes: Sequence[DistortionMode]) -> list[DistortionMode]:
    by_q: dict[tuple[str, int], list[DistortionMode]] = {}
    for m in modes:
        p = m.microscopic_provenance
        if p is None or p.query_order is None:
            raise ValueError("rootless microscopic column provenance or query order is missing")
        by_q.setdefault((p.query_digest, int(p.query_order)), []).append(m)
    ordered_q = []
    for (dig, qo), qms in by_q.items():
        qirs = {m.microscopic_provenance.query_irrep_label for m in qms}  # type: ignore[union-attr]
        if len(qirs) != 1 or None in qirs:
            raise ValueError("one rootless microscopic query order names multiple irreps")
        ord_m, reason = _ordered_microscopic_source_columns(qms)
        if reason is not None:
            raise ValueError(f"rootless microscopic query {dig[:12]} is incomplete: {reason}")
        ordered_q.append((qo, dig, ord_m))
    if len({x[0] for x in ordered_q}) != len(ordered_q):
        raise ValueError("rootless microscopic queries have duplicate source order")
    return [m for _, _, qms in sorted(ordered_q) for m in qms]


def _fixed_displacement_generators(
    actions: Sequence[tuple[np.ndarray, np.ndarray]], orbit_ids: Sequence[str],
) -> dict[str, list[np.ndarray]]:
    """Apply the Reynolds projector to three generators per child orbit.

    Every Cartesian degree of freedom is a linear combination of group
    translates of these generators. P D(g) = P, so this spans Fix(H) even
    when the SMODES seeds fail to span a degenerate little-group space.
    """
    if not actions:
        raise ValueError("a complete child action is required")
    generators: dict[str, list[np.ndarray]] = {}
    seen: set[int] = set()
    for i, oid in enumerate(orbit_ids):
        if not oid or i in seen:
            continue
        orbit = {int(targets[i]) for targets, _ in actions}
        if i not in orbit or orbit & seen or any(orbit_ids[j] != oid for j in orbit):
            raise ValueError("child operations do not preserve a physical parent orbit")
        seen.update(orbit)
        columns = np.zeros((3, len(orbit_ids), 3))
        for targets, rotation in actions:
            columns[:, targets[i], :] += rotation.T
        columns /= len(actions)
        generators.setdefault(oid, []).extend(col for col in columns if np.any(col))
    return {oid: cols for oid, cols in generators.items() if cols}


def _replace_rootless_supplement_basis(
    supplement: ParametricModeResult, microscopic_modes: Sequence[DistortionMode], microscopic_displacements: Mapping[str, np.ndarray], child_lattice: np.ndarray,
    *, fixed_generators: Mapping[str, list[np.ndarray]] | None = None,
) -> ParametricModeResult:
    ref_m, cand_m = list(supplement.modes), list(microscopic_modes)
    if not ref_m or not cand_m:
        raise ValueError("rootless basis replacement requires two nonempty spaces")
    ref_o, cand_o = {str(m.wyckoff_orbit_id or "") for m in ref_m}, {str(m.wyckoff_orbit_id or "") for m in cand_m}
    if "" in ref_o or "" in cand_o:
        raise ValueError("rootless basis replacement requires physical orbit IDs")
    if cand_o != ref_o:
        raise ValueError(f"rootless microscopic columns cross or omit physical orbits: reference={sorted(ref_o)}, candidate={sorted(cand_o)}")
    if fixed_generators is not None and set(fixed_generators) != cand_o:
        raise ValueError("microscopic columns do not cover all nonzero child-fixed parent orbits")
    rkeys, ckeys = [str(m.amplitude_key or m.irrep_label) for m in ref_m], [str(m.amplitude_key or m.irrep_label) for m in cand_m]
    if any(not k for k in rkeys + ckeys) or len(rkeys) != len(set(rkeys)) or len(ckeys) != len(set(ckeys)):
        raise ValueError("rootless mode amplitude keys must be nonempty and unique")
    if set(rkeys) != set(supplement.supercell_displacements):
        raise ValueError("rootless SMODES arrays do not cover the complete reference basis")
    if set(ckeys) != set(microscopic_displacements):
        raise ValueError("rootless ISO arrays do not cover the complete canonical basis")

    orbit_order = list(dict.fromkeys(str(m.wyckoff_orbit_id) for m in ref_m))
    v_modes: list[DistortionMode] = []
    v_arrs: dict[str, np.ndarray] = {}
    lat = np.asarray(child_lattice, dtype=float)
    for oid in orbit_order:
        ref = [m for m in ref_m if str(m.wyckoff_orbit_id) == oid]
        cand = _ordered_complete_microscopic_space([m for m in cand_m if str(m.wyckoff_orbit_id) == oid])
        r_arrs = [np.asarray(supplement.supercell_displacements[str(m.amplitude_key or m.irrep_label)], dtype=float) for m in ref]
        c_arrs = [np.asarray(microscopic_displacements[str(m.amplitude_key or m.irrep_label)], dtype=float) for m in cand]
        shapes = {a.shape for a in r_arrs + c_arrs}
        if len(shapes) != 1 or next(iter(shapes), ()) != (r_arrs[0].shape[0], 3):
            raise ValueError("rootless fixed-space columns use incompatible atom frames")
        reference = r_arrs if fixed_generators is None else fixed_generators[oid]
        val = validate_cartesian_subspaces(reference, c_arrs, lat)
        if not val.matched or val.reference_rank != len(cand) or val.candidate_rank != len(cand):
            raise ValueError(f"rootless ISO space is not the complete child-fixed space for orbit {oid!r}: {val.reason or 'rank_or_dimension_mismatch'}")
        if fixed_generators is not None:
            # The seed space may be proper. It must still be independent and
            # entirely contained in the independently projected fixed space.
            sub = validate_cartesian_subspaces(r_arrs, r_arrs, lat)
            if sub.reference_rank != len(ref) or not validate_cartesian_subspaces(c_arrs, c_arrs + r_arrs, lat).matched:
                raise ValueError(f"SMODES columns are dependent or outside the child-fixed space for orbit {oid!r}")
        elif len(ref) != len(cand):
            raise ValueError(f"reference is not an independent complete child-fixed space for orbit {oid!r}")
        toks: set[str] = set()
        for m, arr in zip(cand, c_arrs, strict=True):
            if m.mode_identity is None or m.microscopic_provenance is None:
                raise ValueError("rootless microscopic identity is incomplete")
            if str(m.mode_identity.orbit_id) != oid:
                raise ValueError("rootless microscopic identity crosses physical orbits")
            vi = replace(m.mode_identity, status="verified", reason=None)
            validate_microscopic_mode_source(vi, m.microscopic_provenance)
            if vi.stable_token in toks:
                raise ValueError("rootless microscopic mode identity is not unique")
            toks.add(vi.stable_token)
            vm = replace(m, mode_identity=vi)
            v_modes.append(vm)
            v_arrs[str(vm.amplitude_key or vm.irrep_label)] = arr
    if len(v_arrs) != len(v_modes):
        raise ValueError("rootless canonical amplitude keys collide across physical orbits")
    return ParametricModeResult(v_modes, v_arrs, {}, supplement.nmod, (supplement.note + "; canonical ISO microscopic basis installed").strip("; "))


def _canonicalize_rootless_supplement(
    parent: Structure, symmetry_info: dict, subgroup: SubgroupInfo, supplement: ParametricModeResult,
    raw_microscopic_modes: Sequence[DistortionMode], rootless_letters: Sequence[str], rootless_orbit_ids: Sequence[str],
    *, fixed_generators: Mapping[str, list[np.ndarray]] | None = None,
) -> ParametricModeResult:
    from backend.method2.distortion_mapper import DistortionMapper  # noqa: PLC0415
    from backend.utils.affine_embeddings import embedding_from_identity, parent_affine_group  # noqa: PLC0415

    sites = list(symmetry_info.get("wyckoff_sites") or [])
    rset = {str(v) for v in rootless_letters}
    cands = _instantiate_bush_modes_by_orbit([m for m in raw_microscopic_modes if str(m.wyckoff_site or "") in rset], sites, rootless_letters, rootless_orbit_ids)
    emb = embedding_from_identity(subgroup, parent_affine_group(parent))
    basis = subgroup.basis_vectors or [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    mapped = DistortionMapper().map_bush_modes_to_supercell(
        parent, sites, cands, basis, cartesian_tolerance=get_config().symmetry_cartesian_tolerance_angstrom,
        subgroup_operations=emb.operations, subgroup_translation_lattice=[[float(v) for v in r] for r in emb.lattice], subgroup_context=subgroup,
    )
    canonical = _replace_rootless_supplement_basis(
        supplement, cands, mapped, np.asarray(build_supercell(parent, basis).lattice.matrix, dtype=float),
        fixed_generators=fixed_generators,
    )
    pcomp = (hm_symbol(int(symmetry_info.get("space_group_number") or 0)) or "P1").replace(" ", "")
    labels: dict[str, str] = {}
    for m in canonical.modes:
        ident = m.mode_identity
        if ident is None or ident.status != "verified":
            raise ValueError("canonical microscopic label requires a verified identity")
        sname, _ = _display_site_label(sites, str(ident.wyckoff_letter), str(ident.orbit_id))
        d = str(m.opd_dir_raw or "").strip() or f"({subgroup.opd_symbol or 'a'})"
        labels[str(m.amplitude_key or m.irrep_label)] = f"{pcomp}[{','.join(ident.k_coordinates)}]{ident.global_irrep}{d}[{sname}:{ident.wyckoff_letter}:dsp]{ident.display_site_irrep}({ident.component_label})"
    return replace(canonical, labels=labels)


def compute_special_modes_with_rootless_supplement(
    parent: Structure, symmetry_info: dict, subgroup: SubgroupInfo, wyckoff_letters: Sequence[str], iso, smodes: SmodesWrapper | None, *,
    kpoints: Sequence | None = None, wyckoff_orbit_ids: Sequence[str] | None = None,
) -> ParametricModeResult:
    req = list(dict.fromkeys(str(v).strip() for v in wyckoff_letters if str(v).strip()))
    req_oseq = [str(v) for v in (wyckoff_orbit_ids or ()) if str(v)]
    req_orbits = set(req_oseq)
    if len(req_orbits) != len(req_oseq):
        raise ValueError("requested physical orbit identities contain duplicates")
    psg = int(symmetry_info.get("space_group_number") or subgroup.parent_sg or 0)
    raw_bush = iso.calc_distortion_modes(psg, subgroup, wyckoff_letters=req)
    micro_diag = ""
    try:
        raw_micro = iso.calc_microscopic_distortion_modes(psg, subgroup, req)
    except (AttributeError, IsodistortError, ValueError, IndexError, np.linalg.LinAlgError) as exc:
        raw_micro, micro_diag = [], f"ISO microscopic query failed: {type(exc).__name__}: {exc}"
    if not raw_micro and not micro_diag:
        micro_diag = "ISO microscopic query returned no columns"
    selected_raw = _select_verified_microscopic_modes(parent, raw_bush, raw_micro, parent_sg=psg)[0] if raw_micro else _unresolved_modes(raw_bush, parent_sg=psg, reason="iso_microscopic_output_unavailable")
    sites = list(symmetry_info.get("wyckoff_sites") or [])
    bush_modes = _instantiate_bush_modes_by_orbit(selected_raw, sites, req, req_oseq)
    if sites:
        rooted_o = {str(m.wyckoff_orbit_id or "") for m in bush_modes if str(m.wyckoff_orbit_id or "")}
        rl_sites = [(i, s) for i, s in enumerate(sites) if str(s.get("wyckoff_letter") or s.get("letter") or "") in req and (not req_orbits or _wyckoff_orbit_id(s, i) in req_orbits) and _wyckoff_orbit_id(s, i) not in rooted_o]
        rootless = list(dict.fromkeys(str(s.get("wyckoff_letter") or s.get("letter") or "") for _, s in rl_sites))
        rl_orbits = [_wyckoff_orbit_id(s, i) for i, s in rl_sites]
    else:
        rooted = {str(m.wyckoff_site or "").strip() for m in bush_modes if str(m.wyckoff_site or "").strip()}
        rootless, rl_orbits = [l for l in req if l not in rooted], []
    if not rootless or smodes is None:
        return ParametricModeResult(bush_modes, {}, {}, 0, "special k: every requested orbit has a BUSH root" if not rootless else "special k: rootless orbit supplement unavailable without smodes")
    supp = compute_parametric_modes(parent, symmetry_info, subgroup, rootless, smodes, kpoints=kpoints, nmod=0, wyckoff_orbit_ids=rl_orbits or None)
    if raw_micro and sites and rl_orbits:
        try:
            supp = _canonicalize_rootless_supplement(parent, symmetry_info, subgroup, supp, raw_micro, rootless, rl_orbits)
        except (ValueError, IsodistortError, np.linalg.LinAlgError) as exc:
            supp = replace(supp, note=(supp.note + f"; canonical ISO microscopic replacement rejected: {exc}").strip("; "))
    parts = [f"special k: verified microscopic roots plus child-fixed supplement on rootless orbit(s) {', '.join(rootless)}"]
    if supp.note:
        parts.append(supp.note)
    if micro_diag:
        parts.append(micro_diag)
    return ParametricModeResult([*bush_modes, *supp.modes], dict(supp.supercell_displacements), dict(supp.labels), 0, "; ".join(parts))


def format_k_token(value: str | int | float | Fraction) -> str:
    f = as_wavevector_fraction(value)
    return str(f.numerator) if f.denominator == 1 else f"{f.numerator}/{f.denominator}"


def parse_k_token(token: str) -> float:
    return float(Fraction(str(token).strip()))


def opd_free_components(opd_dir_raw: str, opd_symbol: str = "") -> list[str]:
    raw = (opd_dir_raw or "").strip()
    body = raw[1:raw.index(")")] if raw.startswith("(") and ")" in raw else raw
    letters = [t.strip() for t in re.split(r"[,;]", body) if re.fullmatch(r"[a-z]", t.strip())]
    return letters or (["a", "b"] if (opd_symbol or "").upper().startswith("C") else ["a"])


def _parent_primitive_basis(parent_sg: int) -> tuple[tuple[Fraction, ...], ...]:
    sym = (hm_symbol(int(parent_sg or 1)) or "P").replace(" ", "")
    return centering_primitive_matrix(next((c for c in sym if c.isalpha()), "P").upper())


def _rational_k_vector(values: Sequence[str | int | float | Fraction] | np.ndarray) -> tuple[Fraction, Fraction, Fraction]:
    return rational_vector(np.asarray(values, dtype=object).reshape(-1))


def _translation_phases(kvec: Sequence[str | int | float | Fraction] | np.ndarray, parent_sg: int) -> tuple[Fraction, Fraction, Fraction]:
    return wavevector_translation_phases(_rational_k_vector(kvec), _parent_primitive_basis(parent_sg))  # type: ignore[return-value]


def _linear_congruence(coefficient: Fraction, target: Fraction) -> tuple[int, int] | None:
    den = math.lcm(coefficient.denominator, target.denominator)
    left, right = int(coefficient * den), int(target * den)
    d = math.gcd(left, den)
    if right % d:
        return None
    mod = den // d
    return (0, 1) if mod == 1 else (((right // d) * pow((left // d) % mod, -1, mod)) % mod, mod)


def _combine_congruences(first: tuple[int, int], second: tuple[int, int]) -> tuple[int, int] | None:
    l, lm = first
    r, rm = second
    d = math.gcd(lm, rm)
    if (r - l) % d:
        return None
    rr = rm // d
    step = 0 if rr == 1 else (((r - l) // d) * pow((lm // d) % rr, -1, rr)) % rr
    mod = lm * rr
    return (l + lm * step) % mod, mod


def _extended_gcd_pair(left: int, right: int) -> tuple[int, int, int]:
    or_, r, ol, cl, ort, cr = int(left), int(right), 1, 0, 0, 1
    while r:
        q = or_ // r
        or_, r, ol, cl, ort, cr = r, or_ - q * r, cl, ol - q * cl, cr, ort - q * cr
    return (-or_, -ol, -ort) if or_ < 0 else (or_, ol, ort)


def _bezout_coefficients(values: Sequence[int]) -> tuple[int, tuple[int, ...]]:
    if not values:
        raise ValueError("Bézout coefficients require at least one integer")
    d, coeffs = int(values[0]), [1]
    for v in values[1:]:
        d, lf, rf = _extended_gcd_pair(d, int(v))
        coeffs = [lf * c for c in coeffs] + [rf]
    return d, tuple(coeffs)


def _exact_harmonic_order(kvec: Sequence[str | int | float | Fraction] | np.ndarray, fundamental: Sequence[str | int | float | Fraction] | np.ndarray, *, parent_sg: int = 1) -> int | None:
    combined = (0, 1)
    for qp, kp in zip(_translation_phases(fundamental, parent_sg), _translation_phases(kvec, parent_sg), strict=True):
        if (sol := _linear_congruence(qp, kp)) is None or (merged := _combine_congruences(combined, sol)) is None:
            return None
        combined = merged
    res, mod = combined
    return res if res > 0 else mod


def _is_parent_gamma_wavevector(kvec: Sequence[str | int | float | Fraction] | np.ndarray, parent_sg: int) -> bool:
    return all(v.denominator == 1 for v in _translation_phases(kvec, parent_sg))


def is_harmonic_of(kvec: np.ndarray, fundamentals: Sequence[np.ndarray], *, max_order: int | None = None, atol: float | None = None, parent_sg: int = 1) -> bool:
    _ = max_order, atol
    return _is_parent_gamma_wavevector(kvec, parent_sg) or any(_exact_harmonic_order(kvec, f, parent_sg=parent_sg) is not None for f in fundamentals)


def _numeric_k(parent_sg: int, label: str, coords: Sequence[str], params: Sequence[str] | None) -> np.ndarray | None:
    toks = official_special_k_coords(parent_sg, label, list(coords), list(params or [])) or [str(c) for c in coords]
    try:
        return np.array([parse_k_token(t) for t in toks], dtype=float)
    except (ValueError, ZeroDivisionError):
        return None


def _eval_affine_k_component(component: str, param_names: Sequence[str], param_values: Sequence[Fraction]) -> Fraction | None:
    text = str(component).replace(" ", "")
    terms = re.findall(r"[+-]?[^+-]+", text) if text else []
    if not terms or "".join(terms) != text:
        return None
    vals, total = dict(zip(param_names, param_values, strict=False)), Fraction(0)
    for term in terms:
        sgn, body = (-1 if term.startswith("-") else 1), (term[1:] if term[:1] in "+-" else term)
        try:
            total += sgn * Fraction(body)
            continue
        except (ValueError, ZeroDivisionError):
            pass
        m = re.fullmatch(r"(\d*)?([A-Za-z][A-Za-z0-9_]*)", body)
        if m is None or m.group(2) not in vals:
            return None
        total += sgn * int(m.group(1) or "1") * vals[m.group(2)]
    return total


def _parametric_kpoint_template(parent_sg: int, kp) -> tuple[list[str], list[str]] | None:
    if (ov := KPOINT_OFFICIAL.get(int(parent_sg), {}).get(str(getattr(kp, "label", "") or "").strip())) is not None:
        return ([str(c) for c in ov[1]], [str(p) for p in ov[2]]) if ov[2] else None
    params = [str(p) for p in (getattr(kp, "parameters", None) or [])]
    return ([str(c) for c in (getattr(kp, "coordinates", None) or [])], params) if params else None


@lru_cache(maxsize=32)
def _parent_space_group_ops(parent_sg: int) -> tuple[SymmOp, ...]:
    try:
        return tuple(SpaceGroup.from_int_number(int(parent_sg)).symmetry_ops)
    except (ValueError, KeyError, TypeError):
        raise ValueError(f"Unknown parent space group {parent_sg}") from None


def _unique_parent_rotations(parent_sg: int) -> list[np.ndarray]:
    out, seen = [], set()
    for op in _parent_space_group_ops(int(parent_sg)):
        rot = np.asarray(op.rotation_matrix, dtype=float)
        key = tuple(np.rint(rot).astype(int).ravel())
        if key not in seen:
            seen.add(key)
            out.append(rot)
    return out


def folding_k_candidates(
    parent_sg: int, kpoints: Sequence, basis: np.ndarray, primary: _KCandidate | None, nmod: int, *, child_centering: str = "P",
) -> list[_KCandidate]:
    """Parent k-points that are Gamma of the child supercell (plus nmod filter)."""
    child_prim = multiply(centering_primitive_matrix(child_centering), rational_matrix(basis))
    parent_prim = _parent_primitive_basis(parent_sg)
    rel_prim = multiply(child_prim, inverse(parent_prim))
    if not is_integral(rel_prim):
        raise ValueError("Subgroup primitive translations must form a sublattice of the parent primitive translation lattice")
    det = abs(int(determinant(rel_prim)))
    if det < 1:
        raise ValueError("Subgroup primitive translation lattice is singular")
    m = np.asarray([[float(v) for v in r] for r in child_prim], dtype=float)
    star_rots = _unique_parent_rotations(parent_sg)

    c_nums, c_dens = [], []
    for cf in parent_prim:
        cd = math.lcm(cf[0].denominator, cf[1].denominator, cf[2].denominator)
        if cd > 1:
            c_nums.append([int(x * cd) for x in cf])
            c_dens.append(cd)
    c_num_T = np.asarray(c_nums, dtype=np.int64).T if c_nums else None
    c_den_arr = np.asarray(c_dens, dtype=np.int64) if c_dens else None
    shift_offs = np.asarray(list(product((-1, 0, 1, 2), repeat=3)), dtype=np.int64)

    canon_cache: dict[tuple[float, float, float], np.ndarray] = {}

    def _canon_arm(kvec: np.ndarray) -> np.ndarray:
        k = np.asarray(kvec, dtype=float)
        ck = (round(float(k[0]), 12), round(float(k[1]), 12), round(float(k[2]), 12))
        if (cached := canon_cache.get(ck)) is not None:
            return cached
        shifts = np.floor(-k).astype(np.int64)[None, :] + shift_offs
        if c_num_T is not None:
            shifts = shifts[np.all((shifts @ c_num_T) % c_den_arr == 0, axis=1)]
        if shifts.shape[0] == 0:
            canon_cache[ck] = k
            return k
        cands = k[None, :] + shifts
        norms = np.sum(cands * cands, axis=1)
        tied = np.flatnonzero(norms <= float(np.min(norms)) + 1e-11)
        best = cands[int(tied[0])] if tied.size == 1 else min(
            (cands[int(i)] for i in tied),
            key=lambda v: (round(float(np.dot(v, v)), 12), tuple(round(abs(float(x)), 12) for x in v), tuple(round(float(x), 12) for x in v)),
        )
        canon_cache[ck] = best
        return best

    def _real_key(arm: np.ndarray) -> tuple[Fraction, ...]:
        phases = wavevector_translation_phases(arm, parent_prim)
        return min(tuple(x % 1 for x in phases), tuple(-x % 1 for x in phases))

    def _star_arms(kvec: np.ndarray) -> list[tuple[np.ndarray, np.ndarray]]:
        arms, akeys = [], set()
        for rot in star_rots:
            try:
                arm = _canon_arm(np.linalg.inv(rot).T @ np.asarray(kvec, dtype=float))
            except np.linalg.LinAlgError:
                continue
            rk = _real_key(arm)
            if rk not in akeys:
                akeys.add(rk)
                arms.append((arm, rot))
        return arms or [(np.asarray(kvec, dtype=float), np.eye(3))]

    # Conjugation pairs the det characters except q = b/2 in primitive
    # reciprocal coordinates, where rel_prim @ b vanishes modulo two.
    fixed = sum(
        all(sum(int(a) * bit for a, bit in zip(row, bits, strict=True)) % 2 == 0 for row in rel_prim)
        for bits in product((0, 1), repeat=3)
    )
    target_n = (det + fixed) // 2
    found: list[_KCandidate] = []
    seen: set[tuple[Fraction, ...]] = set()

    def _add(cand: _KCandidate) -> None:
        if target_n and len(seen) >= target_n:
            return
        for arm, rot in _star_arms(cand.coords):
            prod = m @ arm
            if not (np.all(np.abs(prod - np.rint(prod)) < 1e-7) and k_compatible_with_supercell(arm, m)):
                continue
            rk = _real_key(arm)
            if rk not in seen:
                seen.add(rk)
                found.append(replace(cand, active_coords=np.asarray(arm, dtype=float), arm_rotation=np.asarray(rot, dtype=float)))
                if target_n and len(seen) >= target_n:
                    break

    pvals_pool = sorted({Fraction(0)} | set(param_value_candidates(rel_prim)) | {Fraction(n, det) for n in range(1, det)}, key=lambda f: (f.denominator, f.numerator))
    if primary is not None:
        _add(primary)

    def _kp_rank(kp) -> tuple[int, int, str]:
        if getattr(kp, "is_special", False):
            return (0, 0, str(getattr(kp, "label", "")))
        t = _parametric_kpoint_template(parent_sg, kp)
        return (1, len(t[1]) if t else 99, str(getattr(kp, "label", "")))

    for kp in sorted(kpoints, key=_kp_rank):
        if target_n and len(seen) >= target_n:
            break
        lbl = str(getattr(kp, "label", "") or "").strip()
        if not lbl:
            continue
        if getattr(kp, "is_special", False):
            if (kv := _numeric_k(parent_sg, lbl, list(getattr(kp, "coordinates", None) or []), None)) is not None:
                _add(_KCandidate(lbl, kv, None, tuple(format_k_token(x) for x in kv)))
            continue
        if (tmpl := _parametric_kpoint_template(parent_sg, kp)) is None:
            continue
        t_coords, pnames = tmpl
        for pv in product(pvals_pool, repeat=len(pnames)):
            if target_n and len(seen) >= target_n:
                break
            vals = [_eval_affine_k_component(c, pnames, pv) for c in t_coords]
            if any(v is None for v in vals):
                continue
            kv = np.asarray([float(v) for v in vals], dtype=float)
            ps = [str(v.numerator) if v.denominator == 1 else f"{v.numerator}/{v.denominator}" for v in pv]
            _add(_KCandidate(lbl, kv, ps, tuple(format_k_token(x) for x in kv)))

    if nmod <= 0:
        return found
    if primary is None:
        raise ValueError("Positive nmod requires a resolved primary wavevector")
    q = primary.active_coords if primary.active_coords is not None else primary.coords
    if not k_compatible_with_supercell(q, child_prim):
        raise ValueError("The selected primary arm is incompatible with the child translations")
    return [c for c in found if is_harmonic_of(c.active_coords, [q], parent_sg=parent_sg)]


def _shift_ops(ops: Sequence[SymmOp], origin: np.ndarray) -> list[SymmOp]:
    return [SymmOp.from_rotation_and_translation(r := np.asarray(op.rotation_matrix, dtype=float), np.asarray(op.translation_vector, dtype=float) + origin - r @ origin) for op in ops]


def _child_ops(space_group_number: int, origin: Sequence[float] | None = None, structure: Structure | None = None) -> list[SymmOp]:
    ops = list(_standard_child_ops(int(space_group_number)))
    ov = np.asarray(origin if origin is not None else [0.0, 0.0, 0.0], dtype=float).reshape(3)
    if np.allclose(ov, 0.0):
        return ops
    if structure is None:
        return _shift_ops(ops, ov)
    best_ops, best_score, probe = ops, -1, np.zeros((len(structure), 3), dtype=float)
    for trial in (ov, -ov, np.zeros(3, dtype=float)):
        shifted = _shift_ops(ops, trial)
        score = sum(_transform_displacement(probe, structure, op) is not None for op in shifted)
        if score > best_score:
            best_ops, best_score = shifted, score
        if score == len(ops):
            return shifted
    return best_ops


@lru_cache(maxsize=230)
def _standard_child_ops(space_group_number: int) -> tuple[SymmOp, ...]:
    try:
        from spglib import get_spacegroup_type, get_symmetry_from_database  # noqa: PLC0415

        first_h = ch2_h = 0
        for hn in range(1, 531):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", DeprecationWarning)
                info = get_spacegroup_type(hn)
            if int(info.number) != int(space_group_number):
                continue
            first_h = first_h or hn
            if str(getattr(info, "choice", "") or "") == "2":
                ch2_h = hn
                break
        if hall := (ch2_h or first_h):
            data = get_symmetry_from_database(hall)
            ops, seen = [], set()
            for r, t in zip(data["rotations"], data["translations"], strict=False):
                rot, tr = np.asarray(r, dtype=float), np.mod(np.asarray(t, dtype=float), 1.0)
                tr[np.isclose(tr, 1.0, atol=1e-10)] = 0.0
                k = tuple(np.round(np.concatenate((rot.ravel(), tr)), 10))
                if k not in seen:
                    seen.add(k)
                    ops.append(SymmOp.from_rotation_and_translation(rot, tr))
            if ops:
                return tuple(ops)
    except (ImportError, KeyError, TypeError, ValueError):
        pass
    try:
        return tuple(SpaceGroup.from_int_number(int(space_group_number)).symmetry_ops)
    except (ValueError, KeyError, TypeError):
        raise ValueError(f"Unknown child space group {space_group_number}") from None


def _child_origin_candidates(origin_parent: Sequence[float], basis: np.ndarray, parent_translations: np.ndarray) -> list[np.ndarray]:
    try:
        inv_b = np.linalg.inv(np.asarray(basis, dtype=float))
    except np.linalg.LinAlgError:
        return [np.zeros(3, dtype=float)]
    orig = np.asarray(origin_parent, dtype=float).reshape(3)
    trs = np.asarray(parent_translations, dtype=float).reshape((-1, 3))
    if trs.size == 0:
        trs = np.zeros((1, 3), dtype=float)
    cands, seen = [], set()
    for t in np.vstack((np.zeros((1, 3)), trs)):
        ch = (orig + t) @ inv_b
        ch -= np.floor(ch)
        ch[np.isclose(ch, 1.0, atol=1e-10)] = 0.0
        k = tuple(np.round(ch, 10))
        if k not in seen:
            seen.add(k)
            cands.append(ch)
    return cands


def _element_symbol(species: str) -> str:
    m = re.match(r"([A-Z][a-z]?)", str(species or ""))
    return m.group(1) if m else str(species or "")


def _site_bijection(candidates: Sequence[Sequence[tuple[int, float]]]) -> np.ndarray | None:
    n = len(candidates)
    owner, st = np.full(n, -1, dtype=int), np.full(n, -1, dtype=int)

    def aug(s: int, seen: set[int]) -> bool:
        for t, _ in candidates[s]:
            if t in seen:
                continue
            seen.add(t)
            prev = int(owner[t])
            if prev < 0 or aug(prev, seen):
                owner[t], st[s] = s, t
                return True
        return False

    if any(not aug(s, set()) for s in sorted(range(n), key=lambda i: (len(candidates[i]), i))):
        return None
    if np.any(st < 0) or len(set(st.tolist())) != n:
        raise RuntimeError("validated site matching did not produce a bijection")
    return st


def _periodic_species_bijection(
    source_fractional: np.ndarray, target_fractional: np.ndarray, source_species: Sequence[object],
    target_species: Sequence[object], lattice: Lattice, tolerance_angstrom: float,
) -> np.ndarray | None:
    src, dst = np.asarray(source_fractional, dtype=float), np.asarray(target_fractional, dtype=float)
    if src.ndim != 2 or dst.ndim != 2 or src.shape[1:] != (3,) or dst.shape[1:] != (3,) or len(src) != len(source_species) or len(dst) != len(target_species) or len(src) != len(dst):
        raise ValueError("periodic site matching requires equal N x 3 site arrays")
    tol = float(tolerance_angstrom)
    if not np.isfinite(tol) or tol <= 0.0:
        raise ValueError("site-matching tolerance must be finite and positive in Å")
    dists = np.asarray(lattice.get_all_distances(src, dst), dtype=float)
    cands = []
    for s in range(len(src)):
        opts = sorted(((t, float(dists[s, t])) for t in range(len(dst)) if target_species[t] == source_species[s] and dists[s, t] <= tol), key=lambda it: (it[1], it[0]))
        if not opts:
            return None
        cands.append(opts)
    return _site_bijection(cands)


def _represents_affine_group(
    ops: Sequence[SymmOp], actions: Sequence[tuple[np.ndarray, np.ndarray]],
) -> bool:
    """Check closure modulo cell translations and the induced site action.

    Distinct affine operations may have the same rotation (centering).
    The periodic matching radius alone cannot certify a representation.
    """
    if not ops or len(ops) != len(actions):
        return False
    rotations = np.asarray([rotation for _, rotation in actions])
    translations = np.asarray([op.translation_vector for op in ops])
    if not np.array_equal(rotations, np.rint(rotations)) or not np.all(np.abs(np.rint(np.linalg.det(rotations))) == 1):
        return False
    sites = np.asarray([target for target, _ in actions])
    by_rotation: dict[tuple, list[int]] = {}
    for i, rotation in enumerate(rotations):
        by_rotation.setdefault(tuple(rotation.flat), []).append(i)
    tol = get_config().fractional_coordinate_tolerance
    # Group equal rotations, so the only alternatives per product are
    # centering translations. Check a row of the multiplication table at once.
    width = max(map(len, by_rotation.values()))
    if any(len(group) != width for group in by_rotation.values()):
        return False
    for i, left in enumerate(rotations):
        choices = [by_rotation.get(tuple(rot.flat)) for rot in left @ rotations]
        if any(group is None for group in choices):
            return False
        indices = np.asarray(choices, dtype=int)
        product_t = translations @ left.T + translations[i]
        delta = translations[indices] - product_t[:, None, :]
        matches = np.all(np.abs(delta - np.rint(delta)) <= tol, axis=2)
        if not np.all(matches.sum(axis=1) == 1):
            return False
        if not np.array_equal(sites[i][sites], sites[indices[matches]]):
            return False
    return True


def _displacement_actions(structure: Structure, ops: Sequence[SymmOp], *, atol: float | None = None, require_group: bool = False) -> list[tuple[np.ndarray, np.ndarray]] | None:
    coords = np.asarray(structure.frac_coords, dtype=float)
    tol = get_config().symmetry_cartesian_tolerance_angstrom if atol is None else float(atol)
    if not np.isfinite(tol) or tol <= 0.0:
        raise ValueError("site-matching tolerance must be finite and positive")
    species = [site_composition_key(s) for s in structure]
    actions = []
    for op in ops:
        rot, tr = np.asarray(op.rotation_matrix, dtype=float), np.asarray(op.translation_vector, dtype=float)
        targets = _periodic_species_bijection((coords @ rot.T + tr) % 1.0, coords, species, species, structure.lattice, tol)
        if targets is None:
            return None
        actions.append((targets, rot))
    if require_group and not _represents_affine_group(ops, actions):
        return None
    return actions


def _apply_displacement_action(disp: np.ndarray, targets: np.ndarray, rotation: np.ndarray) -> np.ndarray:
    work = np.asarray(disp, dtype=float)
    out = np.zeros_like(work)
    out[targets] = work @ rotation.T
    return out


def _transform_displacement(disp: np.ndarray, structure: Structure, op: SymmOp, *, atol: float | None = None) -> np.ndarray | None:
    actions = _displacement_actions(structure, [op], atol=atol)
    return None if actions is None else _apply_displacement_action(disp, actions[0][0], actions[0][1])


def _project_invariant(disp: np.ndarray, structure: Structure, ops: Sequence[SymmOp], *, atol: float | None = None, actions: Sequence[tuple[np.ndarray, np.ndarray]] | None = None) -> np.ndarray | None:
    if actions is None:
        actions = _displacement_actions(structure, ops, atol=atol, require_group=True)
    if actions is None:
        return None
    proj = sum((_apply_displacement_action(disp, t, r) for t, r in actions), np.zeros_like(np.asarray(disp, dtype=float))) / float(len(ops))
    return None if float(np.linalg.norm(proj)) < 1e-10 else proj


def _map_smodes_block_to_supercell(block: SmodesModeBlock, supercell: Structure) -> np.ndarray | None:
    dense = block.dense_displacements()
    if dense.size == 0 or len(supercell) == 0 or not block.atoms or not supercell.is_ordered:
        return None
    source_lattice = np.asarray(block.superlattice_cart, dtype=float)
    if source_lattice.shape != (3, 3) or not np.all(np.isfinite(source_lattice)):
        return None
    # _collect_smodes_blocks has transported positions and displacements
    # into the parent frame. Repetition requires a unique periodic image.
    try:
        basis = supercell.lattice.matrix @ np.linalg.inv(source_lattice)
        source = Structure(source_lattice, [_element_symbol(a.species) for a in block.atoms],
                           [a.cart for a in block.atoms], coords_are_cartesian=True)
        child = Structure(supercell.lattice, [_element_symbol(s.species_string) for s in supercell],
                          supercell.frac_coords)
        indices, _ = map_supercell_sites(source, child, basis)
    except (ValueError, np.linalg.LinAlgError):
        return None
    out = dense[indices] @ supercell.lattice.inv_matrix
    return None if float(np.max(np.abs(out))) < 1e-12 else out


def _quadrature_supercell_shift(kvec: np.ndarray, basis: np.ndarray, parent_sg: int = 1) -> np.ndarray | None:
    try:
        k, child, parent = _rational_k_vector(kvec), rational_matrix(basis), _parent_primitive_basis(parent_sg)
        rel = multiply(child, inverse(parent))
    except (TypeError, ValueError, ZeroDivisionError):
        return None
    if not is_integral(rel) or any(sum(r[c] * k[c] for c in range(3)).denominator != 1 for r in child):
        return None
    p_phases = tuple(sum(r[c] * k[c] for c in range(3)) for r in parent)
    period = math.lcm(*(p.denominator for p in p_phases))
    if period <= 2:
        return None
    d, coeffs = _bezout_coefficients((*(int(p * period) % period for p in p_phases), period))
    if d != 1:
        return None
    q = Fraction(period, 4)
    lo = q.numerator // q.denominator
    cands = {lo, lo + (q.denominator != 1)} - {0, period}
    if not cands:
        return None
    mult = min(cands, key=lambda v: (abs(Fraction(v, period) - Fraction(1, 4)), v))
    p_tr = tuple(sum(Fraction(mult * coeffs[r]) * parent[r][c] for r in range(3)) for c in range(3))
    c_inv = inverse(child)
    shift = tuple(sum(p_tr[r] * c_inv[r][c] for r in range(3)) % 1 for c in range(3))
    return None if all(v == 0 for v in shift) else np.asarray([float(v) for v in shift], dtype=float)


def _translation_permutation(structure: Structure, frac_shift: np.ndarray) -> np.ndarray | None:
    coords = np.asarray(structure.frac_coords, dtype=float)
    species = [site_composition_key(s) for s in structure]
    return _periodic_species_bijection(
        (coords - frac_shift) % 1., coords, species, species, structure.lattice,
        get_config().symmetry_cartesian_tolerance_angstrom,
    )


def _parent_primitive_shift_perms(structure: Structure, basis: np.ndarray, parent_sg: int) -> list[np.ndarray]:
    n = len(structure)
    if n == 0:
        return []
    try:
        child, p_prim = rational_matrix(basis), _parent_primitive_basis(parent_sg)
        if not is_integral(multiply(child, inverse(p_prim))):
            return []
        c_inv = inverse(child)
    except (TypeError, ValueError, ZeroDivisionError):
        return []
    ident = np.arange(n, dtype=int)
    perms, seen = [], {tuple(ident.tolist())}
    for prow in p_prim:
        sh_ex = tuple(sum(prow[k] * c_inv[k][c] for k in range(3)) % 1 for c in range(3))
        if all(v == 0 for v in sh_ex):
            continue
        perm = _translation_permutation(structure, np.asarray(sh_ex, dtype=float))
        if perm is None:
            raise ValueError("A parent primitive translation has no species-preserving site bijection")
        key = tuple(perm.tolist())
        if key not in seen:
            seen.add(key)
            perms.append(perm)
    return perms


def _translation_orbit_partners(part: np.ndarray, perms: Sequence[np.ndarray], child_lattice: np.ndarray, max_dim: int) -> list[np.ndarray]:
    if not perms or max_dim <= 1:
        return []
    seed = np.asarray(part, dtype=float)
    s_cart = (seed @ child_lattice).ravel()
    s_nrm = float(np.linalg.norm(s_cart))
    if s_nrm < 1e-12:
        return []
    basis_c, q, partners, head = [s_cart / s_nrm], [seed], [], 0
    while head < len(q) and len(basis_c) < max_dim:
        cur = q[head]
        head += 1
        for perm in perms:
            sh = cur[perm]
            vec = (sh @ child_lattice).ravel()
            for prev in basis_c:
                vec -= float(np.dot(vec, prev)) * prev
            nrm = float(np.linalg.norm(vec))
            if nrm < 1e-5 * s_nrm:
                continue
            basis_c.append(vec / nrm)
            sm = float(np.max(np.abs(sh)))
            partners.append(sh / sm if sm > 1e-12 else sh)
            q.append(sh)
            if len(basis_c) >= max_dim:
                break
    return partners


def _quadrature_partner(disp: np.ndarray, structure: Structure, kvec: np.ndarray, basis: np.ndarray, parent_sg: int = 1) -> np.ndarray | None:
    if (shift := _quadrature_supercell_shift(kvec, basis, parent_sg=parent_sg)) is None:
        return None
    if (perm := _translation_permutation(structure, shift)) is None:
        return None
    v0 = np.asarray(disp, dtype=float).ravel()
    v1 = np.asarray(disp, dtype=float)[perm].ravel()
    n0 = float(np.linalg.norm(v0))
    if n0 < 1e-12:
        return None
    u0 = v0 / n0
    v1 = v1 - float(np.dot(v1, u0)) * u0
    if float(np.linalg.norm(v1)) < 0.05 * n0:
        return None
    out = v1.reshape(disp.shape)
    nrm = float(np.max(np.abs(out)))
    return None if nrm < 1e-12 else out / nrm


def _is_parent_recip_vec(vec: np.ndarray, parent_sg: int) -> bool:
    phases = np.asarray(_parent_primitive_basis(parent_sg), dtype=float) @ vec
    return bool(np.allclose(phases, np.rint(phases), atol=1e-7, rtol=0))


def _same_parent_real_k(first: np.ndarray, second: np.ndarray, parent_sg: int) -> bool:
    f, s = np.asarray(first, dtype=float), np.asarray(second, dtype=float)
    return _is_parent_recip_vec(f - s, parent_sg) or _is_parent_recip_vec(f + s, parent_sg)


def _is_self_conjugate_parent_k(kvec: np.ndarray, parent_sg: int) -> bool:
    return _is_parent_recip_vec(2.0 * np.asarray(kvec, dtype=float), parent_sg)


def _parent_little_group_orbit(
    disp: np.ndarray, structure: Structure, basis: np.ndarray, parent_sg: int, kvec: np.ndarray, dimension: int,
    actions: Sequence[tuple[np.ndarray, np.ndarray]] | None = None,
) -> list[np.ndarray]:
    target, seed, clat = max(int(dimension), 1), np.asarray(disp, dtype=float), np.asarray(structure.lattice.matrix, dtype=float)
    orbit, f_cart = [seed], (seed @ clat).ravel()
    f_nrm = float(np.linalg.norm(f_cart))
    if f_nrm < 1e-12 or target <= 1:
        return orbit
    c_basis = [f_cart / f_nrm]
    for targets, rot in (actions if actions is not None else _parent_little_group_actions(structure, basis, parent_sg, kvec)):
        tf = _apply_displacement_action(seed, targets, rot)
        cart = (tf @ clat).ravel()
        res = cart.copy()
        for prev in c_basis:
            res -= float(np.dot(res, prev)) * prev
        nrm = float(np.linalg.norm(res))
        if nrm > 1e-8 * max(float(np.linalg.norm(cart)), 1.0):
            c_basis.append(res / nrm)
            orbit.append(tf)
            if len(orbit) >= target:
                break
    return orbit


def _parent_little_group_actions(structure: Structure, basis: np.ndarray, parent_sg: int, kvec: np.ndarray) -> list[tuple[np.ndarray, np.ndarray]]:
    bt = np.asarray(basis, dtype=float).T
    try:
        ibt = np.linalg.inv(bt)
    except np.linalg.LinAlgError:
        return []
    out, kv = [], np.asarray(kvec, dtype=float)
    for pop in _parent_space_group_ops(int(parent_sg)):
        rot = np.asarray(pop.rotation_matrix, dtype=float)
        try:
            tk = np.linalg.inv(rot).T @ kv
        except np.linalg.LinAlgError:
            continue
        if _same_parent_real_k(tk, kv, parent_sg):
            cop = SymmOp.from_rotation_and_translation(ibt @ rot @ bt, ibt @ np.asarray(pop.translation_vector, dtype=float))
            if (act := _displacement_actions(structure, [cop])) is not None:
                out.append(act[0])
    return out


def _looks_numeric(token: str) -> bool:
    try:
        parse_k_token(token)
        return True
    except (ValueError, ZeroDivisionError):
        return False


def _harmonic_order(kvec: np.ndarray, primary: np.ndarray | None, *, parent_sg: int = 1) -> int | None:
    if primary is None:
        return None
    return 0 if _is_parent_gamma_wavevector(kvec, parent_sg) else _exact_harmonic_order(kvec, primary, parent_sg=parent_sg)


def _k_family_rank(k_joined: str, primary: _KCandidate | None, *, parent_sg: int = 1) -> tuple:
    try:
        kv = np.array([parse_k_token(p) for p in k_joined.split(",")], dtype=float)
    except (ValueError, ZeroDivisionError):
        return (50, k_joined)
    if primary is None:
        return (1 if np.allclose(kv, 0.0) else 40, k_joined)
    order = _harmonic_order(kv, primary.active_coords if primary.active_coords is not None else primary.coords, parent_sg=parent_sg)
    return (0, k_joined) if order == 1 else ((1, k_joined) if order == 0 else ((1 + order, k_joined) if order is not None else (40, k_joined)))


def _irrep_sort_key(irrep: str) -> tuple:
    m = re.match(r"^([A-Za-z]+)(\d*)([+-]?)$", irrep or "")
    return (m.group(1), int(m.group(2) or 0), m.group(3)) if m else (irrep or "", 0, "")


def _site_irrep_sort_key(site_ir: str) -> tuple:
    m = re.match(r"^([A-Za-z]+)(\d*)([ug]?)(?:_(\d+))?$", site_ir or "")
    return (m.group(1), int(m.group(2) or 0), m.group(3) or "", int(m.group(4) or 0)) if m else (site_ir or "", 0, "", 0)


def _display_site_label(wyckoff_sites: Sequence[dict], letter: str, orbit_id: str = "") -> tuple[str, str]:
    counts: dict[str, int] = {}
    for i, s in enumerate(wyckoff_sites):
        el = str(s.get("species") or "X")
        counts[el] = counts.get(el, 0) + 1
        lbl = str(s.get("display_label") or f"{el}{counts[el]}")
        if str(s.get("wyckoff_letter") or "") == letter and (not orbit_id or _wyckoff_orbit_id(s, i) == orbit_id):
            return lbl, el
    return "X1", "X"


def _iso_kpoint_named(kpoints: Sequence | None, label: str):
    want = (label or "").strip()
    return next((kp for kp in (kpoints or ()) if str(getattr(kp, "label", "") or "").strip() == want), None)


def smodes_k_spec(parent_sg: int, cand: _KCandidate, kpoints: Sequence | None) -> tuple[str, list[str] | None]:
    params = list(cand.params) if cand.params else None
    if params and (iso_kp := _iso_kpoint_named(kpoints, cand.label)) is not None:
        try:
            params = official_kparams_to_iso(parent_sg, cand.label, params, iso_kp)
        except (ValueError, ZeroDivisionError, TypeError):
            params = list(cand.params)
    return cand.label, SmodesWrapper.smodes_kparams(params)


def _collect_smodes_blocks(
    smodes: SmodesWrapper | None, parent: Structure, parent_sg: int, wyckoff_sites: Sequence[dict],
    specs: Sequence[tuple[_KCandidate, tuple[str, list[str] | None]]],
) -> list[SmodesModeBlock]:
    if smodes is None or not hasattr(smodes, "compute_mode_blocks"):
        return []
    plat = np.asarray(parent.lattice.matrix, dtype=float)
    iplat = np.linalg.inv(plat)
    urots = _unique_parent_rotations(parent_sg)

    def _little_rots(kv: np.ndarray) -> list[np.ndarray]:
        out = []
        for rot in urots:
            try:
                if _same_parent_real_k(np.linalg.inv(rot).T @ kv, kv, parent_sg):
                    out.append(rot)
            except np.linalg.LinAlgError:
                pass
        return out or [np.eye(3)]

    # SMODES takes lengths/angles only. Its conventional orthonormal
    # frame (a along x, b in xy) has lower triangular row basis L.
    # L Q = A, L L^T = A A^T. Apply Q once, before star operations.
    # See unsupported_algorithm_proofs.tex, prop:smodes-frame.
    to_parent = np.linalg.solve(np.linalg.cholesky(plat @ plat.T), plat)

    def _transport(blk: SmodesModeBlock, matrix: np.ndarray) -> SmodesModeBlock:
        return replace(blk, superlattice_cart=np.asarray(blk.superlattice_cart) @ matrix,
                       atoms=[SmodesAtom(a.index, a.species, np.asarray(a.cart) @ matrix) for a in blk.atoms],
                       displacements_cart=np.asarray(blk.displacements_cart) @ matrix)

    def _rot_blk(blk: SmodesModeBlock, rot: np.ndarray | None) -> SmodesModeBlock:
        if rot is None or np.array_equal(rot, np.eye(3)):
            return replace(blk)
        return _transport(blk, iplat @ np.asarray(rot, dtype=float).T @ plat)

    uspecs = {(label, tuple(params or ())): (label, params) for _, (label, params) in specs}
    raw_blks = smodes.compute_mode_blocks(parent, parent_sg, list(wyckoff_sites), list(uspecs.values())) or []
    cache: dict[tuple[str, tuple[str, ...]], list[SmodesModeBlock]] = {key: [] for key in uspecs}
    for rb in raw_blks:
        if rb.request_parameters is None:
            # Standalone parsed blocks carry no request metadata. A label
            # alone is usable only if it identifies one requested section.
            choices = [key for key in uspecs if key[0] == rb.k_label]
            if len(choices) != 1:
                raise ValueError("Unresolved SMODES wavevector request")
            key = choices[0]
        else:
            key = (rb.k_label, rb.request_parameters)
        if key not in cache:
            raise ValueError("Unexpected SMODES wavevector request")
        cache[key].append(_transport(rb, to_parent))

    blocks: list[SmodesModeBlock] = []
    for cand, sp in specs:
        part = cache.get((sp[0], tuple(sp[1] or ())), [])
        if not part:
            continue
        toks = tuple(format_k_token(x) for x in cand.coords)
        active = cand.active_coords if cand.active_coords is not None else cand.coords
        atoks = tuple(format_k_token(x) for x in active)
        for rb in part:
            blk = _rot_blk(rb, cand.arm_rotation)
            blk.k_label, blk.k_coords, blk.active_k_coords = cand.label, toks, atoks
            blocks.append(blk)
            deg = int(getattr(rb, "degeneracy", 1) or 1)
            if deg < 2:
                continue
            seed = np.asarray(blk.dense_displacements(), dtype=float).ravel()
            sn = float(np.linalg.norm(seed))
            obasis = [seed / sn] if sn > 1e-12 else []
            for rot in _little_rots(active):
                if np.allclose(rot, np.eye(3), atol=1e-8):
                    continue
                partner = _rot_blk(blk, rot)
                vec = np.asarray(partner.dense_displacements(), dtype=float).ravel()
                for prev in obasis:
                    vec -= float(np.dot(vec, prev)) * prev
                if (nrm := float(np.linalg.norm(vec))) < 1e-8:
                    continue
                obasis.append(vec / nrm)
                partner.k_label, partner.k_coords, partner.active_k_coords = cand.label, toks, atoks
                blocks.append(partner)
                if len(obasis) >= deg:
                    break
    return blocks


def _primary_candidate(subgroup: SubgroupInfo, parent_sg: int, *, nmod: int = 0) -> _KCandidate | None:
    lbl = (subgroup.k_point_label or "").strip()
    if not lbl:
        return None
    toks = official_special_k_coords(parent_sg, lbl, list(subgroup.k_coordinates or []), list(subgroup.k_parameters or [])) or [str(c) for c in (subgroup.k_coordinates or [])]
    if len(toks) != 3:
        return None
    try:
        coords = np.array([parse_k_token(t) for t in toks], dtype=float)
    except (ValueError, ZeroDivisionError):
        return None
    primary = _KCandidate(lbl, coords, list(subgroup.k_parameters or []) or None, tuple(toks))
    raw = str(getattr(subgroup, "k_active_raw", "") or "").strip()
    if not nmod or not raw:
        return primary
    # ISO reports the activated arm separately from the CDML representative.
    # A commensurate active star can comprise powers of one character.
    if not re.fullmatch(r"\([^()]+\)(?:\s*,\s*\([^()]+\))*", raw):
        raise ValueError("Invalid active wavevector list")
    arms = []
    try:
        for entry in re.findall(r"\(([^()]+)\)", raw):
            arms.append(np.array([parse_k_token(t) for t in entry.split(",")]).reshape(3))
    except (ValueError, ZeroDivisionError, OverflowError) as exc:
        raise ValueError("Unresolved active wavevector coordinates") from exc
    star = k_star_fraction_vectors(toks, parent_sg)
    if any(not any(_same_parent_real_k(arm, member, parent_sg) for member in star) for arm in arms):
        raise ValueError("An active wavevector does not belong to the primary star")
    # Point operations are lattice automorphisms, so arms have equal
    # finite order. If they share a cyclic subgroup any arm generates it.
    if not all(is_harmonic_of(arm, [arms[0]], parent_sg=parent_sg) for arm in arms[1:]):
        raise ValueError("Independent active arms require a multi-frequency model")
    return replace(primary, active_coords=arms[0])


def _linearly_independent_mode_items(items: Sequence[tuple[str, DistortionMode, np.ndarray, str]], lattice: np.ndarray, *, rtol: float = 1e-8) -> list[tuple[str, DistortionMode, np.ndarray, str]]:
    cbasis, kept, lat = [], [], np.asarray(lattice, dtype=float)
    for it in items:
        orig = (np.asarray(it[2], dtype=float) @ lat).ravel()
        onrm = float(np.linalg.norm(orig))
        if onrm < 1e-12:
            continue
        res = orig.copy()
        for prev in cbasis:
            res -= float(np.dot(res, prev)) * prev
        rnrm = float(np.linalg.norm(res))
        if rnrm <= rtol * onrm:
            continue
        res /= rnrm
        for prev in cbasis:
            res -= float(np.dot(res, prev)) * prev
        if (rnrm := float(np.linalg.norm(res))) <= rtol:
            continue
        cbasis.append(res / rnrm)
        kept.append(it)
    return kept


def compute_parametric_modes(
    parent: Structure, symmetry_info: dict, subgroup: SubgroupInfo, wyckoff_letters: Sequence[str], smodes: SmodesWrapper, *,
    iso=None, kpoints: Sequence | None = None, nmod: int = 0, wyckoff_orbit_ids: Sequence[str] | None = None,
) -> ParametricModeResult:
    """Complete displacive modes for a parametric-k isotropy subgroup."""
    nmod = validate_modulation_count(nmod)
    psg = int(symmetry_info.get("space_group_number") or subgroup.parent_sg or 0)
    wsites = list(symmetry_info.get("wyckoff_sites") or [])
    basis = np.asarray(subgroup.basis_vectors or [[1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float)
    supercell = build_supercell(parent, basis)
    parent_idx, parent_trs = map_supercell_sites(parent, supercell, basis)
    ops, d_actions = [], None
    for co in _child_origin_candidates(subgroup.origin or [0.0, 0.0, 0.0], basis, parent_trs):
        tops = _child_ops(int(subgroup.space_group_number or 1), origin=co, structure=supercell)
        if (tact := _displacement_actions(supercell, tops, require_group=True)) is not None:
            ops, d_actions = tops, tact
            break
    if d_actions is None:
        return ParametricModeResult([], {}, {}, nmod, "child space-group operations do not act completely on the supercell")

    req_lets = tuple(dict.fromkeys(str(v) for v in wyckoff_letters if str(v)))
    allowed_lets = set(req_lets)
    req_orbits = {str(v) for v in (wyckoff_orbit_ids or ()) if str(v)}
    site_by_o, o_of_p, l_of_o = {}, {}, {}
    for i, s in enumerate(wsites):
        oid, lt = _wyckoff_orbit_id(s, i), str(s.get("wyckoff_letter") or "")
        site_by_o[oid], l_of_o[oid] = s, lt
        o_of_p[int(s["representative_index"])] = oid
        for eq in s.get("equivalent_indices") or []:
            o_of_p[int(eq)] = oid
    allowed_o = {oid for oid, lt in l_of_o.items() if (not allowed_lets or lt in allowed_lets) and (not req_orbits or oid in req_orbits)}
    primary = _primary_candidate(subgroup, psg, nmod=nmod)
    kpoints = kpoints or []
    ch_cent = next((c.upper() for c in str(subgroup.space_group_symbol or "P").strip() if c.upper() in "PABCIFR"), "P")
    candidates = folding_k_candidates(psg, kpoints, basis, primary, nmod, child_centering=ch_cent)

    specs, seen_sp = [], set()
    for cand in candidates:
        act = cand.active_coords if cand.active_coords is not None else cand.coords
        sk = (cand.label, tuple(cand.params or ()), tuple(format_k_token(v) for v in act))
        if sk not in seen_sp:
            seen_sp.add(sk)
            specs.append((cand, smodes_k_spec(psg, cand, kpoints)))
    blocks = _collect_smodes_blocks(smodes, parent, psg, wsites, specs)
    pcomp = (hm_symbol(psg) or str(symmetry_info.get("space_group_symbol") or "P1")).replace(" ", "")

    orbit_order = [_wyckoff_orbit_id(s, i) for i, s in enumerate(wsites) if _wyckoff_orbit_id(s, i) in allowed_o]
    ol_counts: dict[str, int] = {}
    for oid in orbit_order:
        ol_counts[l_of_o.get(oid, "")] = ol_counts.get(l_of_o.get(oid, ""), 0) + 1

    def _k_toks(blk: SmodesModeBlock) -> tuple[str, ...]:
        if raw := tuple(format_k_token(parse_k_token(t)) if _looks_numeric(t) else str(t) for t in (blk.k_coords or ())):
            return raw
        m = next((c for c in candidates if c.label == blk.k_label), None)
        return tuple(format_k_token(x) for x in m.coords) if m is not None else ("0", "0", "0")

    grouped: dict[tuple, list[tuple[SmodesModeBlock, np.ndarray, str]]] = {}
    p_act_cache: dict[tuple[str, ...], list[tuple[np.ndarray, np.ndarray]]] = {}
    clat = np.asarray(supercell.lattice.matrix, dtype=float)
    iclat = np.linalg.inv(clat)
    prim_perms = _parent_primitive_shift_perms(supercell, basis, psg)

    for blk in blocks:
        if (disp := _map_smodes_block_to_supercell(blk, supercell)) is None:
            continue
        by_o: dict[str, np.ndarray] = {}
        for j in range(len(supercell)):
            if (oid := o_of_p.get(int(parent_idx[j]), "")) in allowed_o:
                by_o.setdefault(oid, np.zeros_like(disp))[j] = disp[j]
        ktoks = _k_toks(blk)
        for oid, part in by_o.items():
            if float(np.max(np.abs(part))) < 1e-10:
                continue
            lt = l_of_o.get(oid, "")
            gkey = (ktoks, blk.irrep, oid, lt)
            grouped.setdefault(gkey, []).append((blk, part, lt))
            deg = int(getattr(blk, "degeneracy", 1) or 1)
            if deg < 2:
                continue
            ptoks = blk.active_k_coords or ktoks
            try:
                kv = np.array([parse_k_token(t) for t in ptoks], dtype=float)
            except (ValueError, ZeroDivisionError):
                continue
            if _is_self_conjugate_parent_k(kv, psg):
                ak = tuple(str(t) for t in ptoks)
                pacts = p_act_cache.setdefault(ak, _parent_little_group_actions(supercell, basis, psg, kv))
                grouped[gkey].extend((blk, opart, lt) for opart in _parent_little_group_orbit(part, supercell, basis, psg, kv, deg, actions=pacts)[1:])
            if prim_perms:
                grouped[gkey].extend((blk, p, lt) for p in _translation_orbit_partners(part, prim_perms, clat, deg))
            elif (partner := _quadrature_partner(part, supercell, kv, basis, parent_sg=psg)) is not None:
                grouped[gkey].append((blk, partner, lt))

    collected, used_keys = [], set()
    for (ktoks, irrep, oid, lt), gitems in grouped.items():
        proj_items, cbasis = [], []
        for blk, part, ilt in gitems:
            if (proj := _project_invariant(part, supercell, ops, actions=d_actions)) is None:
                continue
            cart = (proj @ clat).ravel()
            for prev in cbasis:
                cart -= float(np.dot(cart, prev)) * prev
            if (nrm := float(np.linalg.norm(cart))) < 1e-8:
                continue
            cart /= nrm
            cbasis.append(cart.copy())
            proj_items.append((blk, cart.reshape((-1, 3)) @ iclat, ilt))
        if not proj_items:
            continue
        sorted_items = sorted(proj_items, key=lambda it: -float(np.sum((it[1] @ clat) ** 2)))
        rep_i = int((site_by_o.get(oid) or {}).get("representative_index", 0))
        sname, _ = _display_site_label(wsites, lt, oid)
        kj = ",".join(ktoks) if ktoks else "0,0,0"
        stoken = f"{lt}@{_orbit_key_token(oid)}" if ol_counts.get(lt, 0) > 1 else lt
        for bi, (blk, part, _) in enumerate(sorted_items):
            rep_arr = np.zeros(3, dtype=float)
            for ci in range(len(supercell)):
                if int(parent_idx[ci]) == rep_i:
                    arr = np.asarray(part[ci], dtype=float) @ basis
                    if float(np.linalg.norm(arr)) > float(np.linalg.norm(rep_arr)):
                        rep_arr = arr.copy()
            comp = _component_label(bi)
            nrm = float(np.max(np.abs(part)))
            npart = part / nrm if nrm > 1e-16 else part
            base_k = f"{irrep}[{kj}]__{stoken}__unresolved({comp})"
            key, n_dup = base_k, 2
            while key in used_keys:
                key, n_dup = f"{base_k}_{n_dup}", n_dup + 1
            used_keys.add(key)
            ident = ModeIdentity.unresolved(parent_sg=psg, global_irrep=irrep, k_coordinates=tuple(ktoks), wyckoff_letter=lt, orbit_id=oid, reason="smodes_basis_has_no_iso_microscopic_identity")
            bm = [BushMode(irrep, subgroup.opd_symbol, lt, list(parent[rep_i].frac_coords), displacements=[rep_arr.tolist()])]
            mode = DistortionMode(irrep, max(len(sorted_items), 1), "displacive", wyckoff_site=lt, k_point_label=blk.k_label or (irrep[:2] if irrep else (subgroup.k_point_label or "")),
                                  opd_symbol=subgroup.opd_symbol, bush_modes=bm, amplitude_key=key, site_irrep="", k_coords_label=kj, opd_component=comp, wyckoff_orbit_id=oid, mode_identity=ident)
            collected.append((key, mode, npart, f"{pcomp}[{kj}]{irrep}[{sname}:{lt}:dsp]?"))

    if not collected:
        return ParametricModeResult([], {}, {}, nmod, "parametric k: smodes returned no child-invariant displacive modes")
    kept = _linearly_independent_mode_items(collected, clat)
    kept.sort(key=lambda it: (orbit_order.index(str(it[1].wyckoff_orbit_id or "")) if str(it[1].wyckoff_orbit_id or "") in orbit_order else 99,
                              _k_family_rank(it[1].k_coords_label or "", primary, parent_sg=psg), _irrep_sort_key(it[1].irrep_label or ""),
                              _site_irrep_sort_key(it[1].site_irrep or ""), it[1].opd_component or "a"))
    unresolved = ParametricModeResult([m for _, m, _, _ in kept], {k: d for k, _, d, _ in kept}, {k: l for k, _, _, l in kept}, nmod)

    exact_fs = str(getattr(subgroup, "method3_route_resolution", "")) == "exact_fixed_space"
    m_meth = "calc_embedding_microscopic_distortion_modes" if exact_fs else "calc_parametric_microscopic_distortion_modes"
    if iso is None or not hasattr(iso, m_meth):
        return _with_unresolved_identity_reason(unresolved, "iso_microscopic_output_unavailable; " + _parametric_microscopic_query_context(psg, subgroup, None))
    prim_iso_p: list[str] | None = None
    if primary is not None and not exact_fs:
        ptoks = tuple(format_k_token(v) for v in primary.coords)
        for cand, sp in specs:
            if cand.label == primary.label and tuple(format_k_token(v) for v in cand.coords) == ptoks:
                prim_iso_p = list(sp[1] or ())
                break
    if prim_iso_p is None and not exact_fs:
        return _with_unresolved_identity_reason(unresolved, "primary_kvalue_unresolved; " + _parametric_microscopic_query_context(psg, subgroup, None))
    qctx = _parametric_microscopic_query_context(psg, subgroup, prim_iso_p)
    try:
        raw_micro = iso.calc_embedding_microscopic_distortion_modes(psg, subgroup, req_lets) if exact_fs else iso.calc_parametric_microscopic_distortion_modes(psg, subgroup, req_lets, primary_k_parameters=prim_iso_p or ())
        orbit_ids = [o_of_p.get(int(i), "") for i in parent_idx]
        fixed = _fixed_displacement_generators(d_actions, [oid if oid in allowed_o else "" for oid in orbit_ids]) if nmod == 0 else None
        canonical = _canonicalize_rootless_supplement(
            parent, symmetry_info, subgroup, unresolved, raw_micro, req_lets,
            [o for o in site_by_o if o in (req_orbits or allowed_o)], fixed_generators=fixed,
        )
    except (AttributeError, IsodistortError, ValueError, IndexError, np.linalg.LinAlgError) as exc:
        return _with_unresolved_identity_reason(unresolved, f"parameter_k_microscopic_canonicalization_rejected; criterion={type(exc).__name__}: {exc}; {qctx}")
    return replace(canonical, note=(canonical.note + ("; complete exact-fixed-space ISO basis installed" if exact_fs else "; complete commensurate parameter-k ISO basis installed")).strip("; "))
