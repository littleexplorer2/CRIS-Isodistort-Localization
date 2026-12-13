"""畸变模式映射器 - 将 iso（DISPLAY BUSH）输出的模式基矢映射到每个原子的位移向量。"""

import math
import re
from collections.abc import Sequence
from dataclasses import dataclass, replace
from fractions import Fraction
from typing import Literal

import numpy as np
from pymatgen.core import Lattice, Structure
from pymatgen.symmetry.groups import SpaceGroup

from backend.input_cif import build_supercell
from backend.models.iso_mode_models import (
    MicroscopicColumnProvenance,
    ModeIdentity,
    microscopic_atom_order_id,
    validate_microscopic_mode_source,
    validate_signed_cartesian_columns,
)
from backend.utils.lattice import (
    as_fraction, centering_primitive_matrix, determinant, inverse, rational_matrix,
    real_translation_character_sign, wavevector_translation_phases,
)
from backend.utils.opd_format import k_star_fraction_vectors, resolve_active_k_star_coordinates
from backend.wrappers import BushMode, DistortionMode, MicroscopicDomainExtensionEvidence, SubgroupInfo
from backend.wrappers.iso_wrapper import (
    microscopic_bush_column_digest,
    microscopic_bush_row_digest,
    microscopic_bush_source_float_column_digest,
    microscopic_subgroup_translation_lattice,
    validate_microscopic_distortion_mode_source,
    validate_microscopic_domain_extension_bindings,
)

MappedColumnRelationStatus = Literal["canonical", "unverified", "scalar_verified"]
_LETTER_AXIS = {"x": 0, "y": 1, "z": 2, "a": 0, "b": 1, "g": 2}
_TERM_RE = re.compile(r"(?P<sign>[+-]?)(?:(?P<coeff>(?:\d+(?:\.\d*)?|\.\d+)(?:/[1-9]\d*)?)(?P<alpha>[a-zA-Z]+)?|(?P<bare_alpha>[a-zA-Z]+))")


@dataclass(frozen=True)
class MappedMicroscopicColumn:
    """One mapped column plus immutable ISO source-column evidence."""

    mode_id: str
    amplitude_key: str
    frame_id: str
    atom_order_id: str
    displacements: np.ndarray
    provenance: MicroscopicColumnProvenance
    relation_status: MappedColumnRelationStatus = "unverified"
    current_over_canonical_signed_scale: float | None = None
    cartesian_residual_angstrom: float | None = None
    atom_ids: tuple[str, ...] = ()
    mode_identity: ModeIdentity | None = None
    domain_extension_evidence: MicroscopicDomainExtensionEvidence | None = None

    def __post_init__(self) -> None:
        if not (self.mode_id.strip() and self.amplitude_key.strip() and self.frame_id.strip() and self.atom_order_id.strip()):
            raise ValueError("mapped microscopic columns require nonempty mode, amplitude, frame, and atom-order IDs")
        aids = tuple(str(v).strip() for v in self.atom_ids)
        if not aids or any(not v for v in aids) or len(set(aids)) != len(aids):
            raise ValueError("mapped microscopic column atom IDs must be nonempty and unique")
        if self.atom_order_id != microscopic_atom_order_id(aids):
            raise ValueError("mapped microscopic atom-order ID does not match its atom IDs")
        if self.mode_identity is None:
            raise ValueError("mapped microscopic column requires a ModeIdentity")
        validate_microscopic_mode_source(self.mode_identity, self.provenance, mode_id=self.mode_id, require_resolved_provenance=True)
        if self.provenance.source_frame_id != self.frame_id or self.provenance.source_atom_order_id != self.atom_order_id:
            raise ValueError("mapped microscopic provenance frame or atom-order mismatch")
        ext = self.domain_extension_evidence
        if ext is not None and (ext.canonical_source_column_token != self.provenance.exact_source_token or ext.canonical_source_order_key != self.provenance.source_order_key):
            raise ValueError("mapped domain extension is bound to another source column or index")
        arr = np.asarray(self.displacements, dtype=float)
        if arr.ndim != 2 or arr.shape != (len(aids), 3) or not np.all(np.isfinite(arr)):
            raise ValueError("mapped microscopic displacement must be finite (n_atoms, 3) matching atom IDs")
        imm = np.array(arr, dtype=float, copy=True)
        imm.setflags(write=False)
        object.__setattr__(self, "atom_ids", aids)
        object.__setattr__(self, "displacements", imm)
        sc, res = self.current_over_canonical_signed_scale, self.cartesian_residual_angstrom
        if self.relation_status == "unverified":
            if sc is not None or res is not None:
                raise ValueError("unverified mapped columns cannot expose scalar diagnostics")
        elif self.relation_status == "canonical":
            if sc != 1.0 or res != 0.0:
                raise ValueError("canonical mapped columns require unit scale and zero residual")
        elif self.relation_status == "scalar_verified":
            if sc is None or not np.isfinite(sc) or sc == 0.0 or res is None or not np.isfinite(res) or res < 0:
                raise ValueError("verified mapped columns require finite nonzero scale and non-negative residual")
        else:
            raise ValueError("unknown mapped microscopic column relation status")


@dataclass(frozen=True)
class _ExactTranslationLattice:
    basis: tuple[tuple[Fraction, Fraction, Fraction], ...]
    inverse: np.ndarray
    metric: Lattice


def _make_exact_translation_lattice(basis: Sequence[Sequence[Fraction | int]], parent_lattice: np.ndarray) -> _ExactTranslationLattice:
    eb = tuple(tuple(Fraction(v) for v in row) for row in basis)
    fb, lat = np.asarray(eb, dtype=float), np.asarray(parent_lattice, dtype=float)
    if fb.shape != (3, 3) or abs(float(np.linalg.det(fb))) < 1e-12:
        raise ValueError("exact translation lattice must be nonsingular 3x3")
    if lat.shape != (3, 3) or not np.all(np.isfinite(lat)):
        raise ValueError("parent lattice must be finite 3x3")
    return _ExactTranslationLattice(eb, np.linalg.inv(fb), Lattice(fb @ lat))


def _snap_to_exact_translation(parent_delta: np.ndarray, lattice: _ExactTranslationLattice, cartesian_tolerance: float) -> tuple[Fraction, Fraction, Fraction] | None:
    delta = np.asarray(parent_delta, dtype=float)
    if delta.shape != (3,) or not np.all(np.isfinite(delta)):
        return None
    dist, image = lattice.metric.get_distance_and_image(delta @ lattice.inverse, np.zeros(3))
    if float(dist) > cartesian_tolerance:
        return None
    coeffs = tuple(int(v) for v in image)
    return tuple(sum(Fraction(coeffs[r]) * lattice.basis[r][c] for r in range(3)) for c in range(3))  # type: ignore[return-value]


def _has_exact_unit_phase(k_arms: Sequence[Sequence[Fraction]], translation: Sequence[Fraction]) -> bool:
    return all(sum(Fraction(arm[i]) * Fraction(translation[i]) for i in range(3)).denominator == 1 for arm in k_arms)


def _common_character(arms, translation, *, signed: bool) -> int:
    """One real displacement can be transported only by a common real phase."""
    if _has_exact_unit_phase(arms, translation):
        return 1
    if signed:
        try:
            if all(real_translation_character_sign(k, translation) == -1 for k in arms):
                return -1
        except ValueError:
            return 0
    return 0


def _project_printed_column(arrows, half_steps, translations, arms):
    """Least-squares reconstruction on one translation orbit, one source column.

    The phase tuples distinguish characters even for a centered parent.
    Conjugates are required for a real field. Only accept the orthogonal
    projection when every transported print interval contains it.
    """
    phases = set()
    for arm in arms:
        values = wavevector_translation_phases(arm, translations)
        for sign in (1, -1):
            phases.add(tuple((sign * v) % 1 for v in values))
    if not phases or not translations:
        raise ValueError("a nonempty character system is required")
    basis = np.exp(2j * np.pi * np.asarray(sorted(phases), dtype=float).T)
    count = len(translations)
    # Reduced arguments in [0, 2π], two complex dot products of lengths
    # N and r, plus the phase evaluation. This guard covers roundoff only.
    eps = 32 * (count + len(phases)) * np.finfo(float).eps
    if np.max(np.abs(basis.conj().T @ basis / count - np.eye(len(phases)))) > eps:
        raise ValueError("translation characters are not orthogonal on this orbit")
    projected = basis @ (basis.conj().T @ arrows / count)
    noise = eps * max(1.0, float(np.max(np.abs(arrows))))
    # Exact rows (integer/rational tokens) are equality constraints.
    # The character columns all have the same norm. The minimum-norm
    # coefficient correction thus minimizes the change in sample space.
    for axis in range(arrows.shape[1]):
        exact = half_steps[:, axis] == 0
        error = arrows[exact, axis] - projected[exact, axis]
        if np.any(np.abs(error) > noise):
            correction = np.linalg.lstsq(basis[exact], error, rcond=None)[0]
            projected[:, axis] += basis @ correction
    if not np.isfinite(projected).all() or np.max(np.abs(projected.imag)) > noise:
        raise ValueError("real character projection is not numerically resolved")
    if np.any(np.abs(projected.real - arrows) > half_steps + noise):
        raise ValueError("mode character projection falls outside ISO print precision")
    # Retain exact zeros and rational source entries.
    return np.where(np.abs(projected.real - arrows) <= noise, arrows, projected.real)


def _translation_orbits(positions, indices, parent_lattice, child_basis, tolerance):
    """Certify each complete set of parent translations modulo the child cell."""
    basis = rational_matrix(child_basis)
    order = abs(determinant(basis) / determinant(parent_lattice.basis))
    if order.denominator != 1:
        raise ValueError("nonintegral child translation index")
    dual = tuple(zip(*inverse(basis), strict=True))
    remaining = set(indices)
    while remaining:
        start = min(remaining)
        orbit = {}
        for j in sorted(remaining):
            t = _snap_to_exact_translation(positions[j] - positions[start], parent_lattice, tolerance)
            if t is not None:
                orbit[j] = t
        residues = {tuple(v % 1 for v in wavevector_translation_phases(t, dual)) for t in orbit.values()}
        if len(residues) != order or len(orbit) != order:
            raise ValueError("incomplete or duplicate translation orbit for mode reconstruction")
        remaining.difference_update(orbit)
        yield list(orbit), list(orbit.values())


def verify_mapped_microscopic_columns(
    canonical: Sequence[MappedMicroscopicColumn], current: Sequence[MappedMicroscopicColumn],
    reference_lattice: Sequence[Sequence[float]], *, rtol: float = 1e-8, atol_angstrom: float = 1e-10,
) -> tuple[MappedMicroscopicColumn, ...]:
    if not canonical or not current:
        raise ValueError("mapped microscopic column sets cannot be empty")
    c_by_id, cur_by_id = {c.mode_id: c for c in canonical}, {c.mode_id: c for c in current}
    if len(c_by_id) != len(canonical) or len(cur_by_id) != len(current):
        raise ValueError("mapped microscopic mode IDs are not unique")
    if set(c_by_id) != set(cur_by_id):
        raise ValueError("mapped microscopic source columns are missing or unexpected")
    if len({(c.frame_id, c.atom_order_id, c.atom_ids) for c in canonical}) != 1:
        raise ValueError("canonical mapped microscopic columns use inconsistent frame or atom order")

    ord_c = list(canonical)
    ord_cur = [cur_by_id[c.mode_id] for c in ord_c]
    for src, cand in zip(ord_c, ord_cur, strict=True):
        if src.relation_status != "canonical":
            raise ValueError("canonical mapped source column is not marked canonical")
        for attr, lbl in (
            ("mode_identity", "mode identity"), ("amplitude_key", "amplitude-key"), ("frame_id", "mode frame"),
            ("atom_order_id", "atom-order"), ("atom_ids", "atom ID order"), ("provenance", "exact source provenance"),
            ("domain_extension_evidence", "domain-extension evidence"),
        ):
            if getattr(src, attr) != getattr(cand, attr):
                raise ValueError(f"mapped microscopic {lbl} mismatch")

    al = validate_signed_cartesian_columns([c.displacements for c in ord_c], [c.displacements for c in ord_cur], np.asarray(reference_lattice, dtype=float), rtol=rtol, atol=atol_angstrom)
    if not al.matched:
        raise ValueError("mapped microscopic columns are not uniquely signed-scaled sources: " + al.reason)
    if al.canonical_to_current != tuple(range(len(ord_c))):
        raise ValueError("mapped microscopic column data are attached to the wrong source IDs")
    return tuple(
        replace(cand, relation_status="scalar_verified", current_over_canonical_signed_scale=sc, cartesian_residual_angstrom=res)
        for cand, sc, res in zip(ord_cur, al.current_over_canonical_scales, al.cartesian_residuals, strict=True)
    )


def _check_direct_bush_digests(mode: DistortionMode, provenance: MicroscopicColumnProvenance, prefix: str, vec_word: str = "vectors") -> None:
    if microscopic_bush_row_digest(mode.bush_modes) != provenance.exact_row_digest:
        raise ValueError(f"{prefix} rows differ from exact source provenance")
    if microscopic_bush_source_float_column_digest(mode.bush_modes) != provenance.source_float_column_digest:
        raise ValueError(f"{prefix} {vec_word} differ from exact source provenance")


class DistortionMapper:
    """畸变模式 -> 原子位移 映射器。"""

    def map_modes_to_atoms(
        self, structure: Structure, wyckoff_sites: list[dict], modes: list[DistortionMode], *, subgroup_context: SubgroupInfo | None = None,
    ) -> dict:
        mapped = self.map_bush_modes_to_supercell(structure, wyckoff_sites, modes, np.eye(3).tolist(), subgroup_context=subgroup_context)
        result = {}
        for mode in modes:
            key = str(mode.amplitude_key or mode.irrep_label)
            if key in result:
                raise ValueError("BUSH modes require unique amplitude keys")
            letter = mode.wyckoff_site or ""
            if not letter:
                nz = {b.wyckoff_letter for b in mode.bush_modes if any(np.any(np.asarray(v, dtype=float)) for v in b.displacements)}
                if len(nz) == 1:
                    letter = next(iter(nz))
            result[key] = {"mode": mode, "displacements": mapped[key], "wyckoff_letter": letter}
        return result

    def map_bush_modes_to_supercell(
        self, structure: Structure, wyckoff_sites: list[dict], modes: list[DistortionMode], basis_vectors: list[list[float]], *,
        cartesian_tolerance: float = 1e-4, subgroup_operations: Sequence[object] | None = None,
        subgroup_translation_lattice: Sequence[Sequence[float]] | None = None, subgroup_context: SubgroupInfo | None = None,
    ) -> dict[str, np.ndarray]:
        if not modes:
            return {}
        basis = np.asarray(basis_vectors, dtype=float)
        if basis.shape != (3, 3) or not np.all(np.isfinite(basis)) or abs(float(np.linalg.det(basis))) < 1e-12:
            raise ValueError("subgroup basis must be a finite nonsingular 3x3 matrix")
        if cartesian_tolerance <= 0 or not np.isfinite(cartesian_tolerance):
            raise ValueError("cartesian_tolerance must be finite and positive")

        child = build_supercell(structure, basis)
        inv_basis = np.linalg.inv(basis)
        t_basis = np.asarray(subgroup_translation_lattice if subgroup_translation_lattice is not None else basis, dtype=float)
        if t_basis.shape != (3, 3) or not np.all(np.isfinite(t_basis)) or abs(float(np.linalg.det(t_basis))) < 1e-12:
            raise ValueError("subgroup primitive translation lattice must be a finite nonsingular 3x3 matrix")
        t_inv = np.linalg.inv(t_basis)
        parent_lat = np.asarray(structure.lattice.matrix, dtype=float)
        t_metric = Lattice(t_basis @ parent_lat)
        sub_t_cart = np.asarray(t_metric.matrix, dtype=float)
        sub_fast = cartesian_tolerance * float(np.linalg.norm(np.linalg.inv(sub_t_cart), ord=2)) < 0.45

        parent_t_lats: dict[int, _ExactTranslationLattice] = {}
        parent_coords = np.asarray(structure.frac_coords, dtype=float)
        child_as_parent = np.asarray(child.frac_coords, dtype=float) @ basis

        ext_bindings = []
        for mode in modes:
            if (ext := mode.microscopic_domain_extension) is None:
                continue
            if mode.mode_identity is None or mode.microscopic_provenance is None:
                raise ValueError("domain-extended microscopic mode lacks source evidence")
            if microscopic_bush_column_digest(mode.bush_modes) != ext.extended_column_digest:
                raise ValueError("domain-extended microscopic mode differs from its verified full-domain column")
            ext_bindings.append((mode.mode_identity, mode.microscopic_provenance, ext))
        validate_microscopic_domain_extension_bindings(ext_bindings)

        child_parent_idx: list[int] = []
        for ci, coord in enumerate(child_as_parent):
            best_i, best_d = -1, float("inf")
            for pi, pcoord in enumerate(parent_coords):
                if child[ci].species == structure[pi].species:
                    d = float(structure.lattice.get_distance_and_image(pcoord, coord)[0])
                    if d < best_d:
                        best_i, best_d = pi, d
            if best_i < 0 or best_d > cartesian_tolerance:
                raise ValueError(f"cannot map child atom to a chemically matching parent site: child index {ci}, residual {best_d:.6g} Å")
            child_parent_idx.append(best_i)

        parent_groups = [(str(s["wyckoff_letter"]), str(s.get("orbit_id") or ""), {int(v) for v in s["equivalent_indices"]}, [int(v) for v in s["equivalent_indices"]], s) for s in wyckoff_sites]
        op_data: list[tuple[np.ndarray, np.ndarray]] = []
        for op in subgroup_operations or ():
            rot, tr = np.asarray(op.rotation, dtype=float), np.asarray(op.translation, dtype=float)
            if rot.shape != (3, 3) or tr.shape != (3,):
                raise ValueError("subgroup Seitz operations must contain R(3x3), t(3)")
            op_data.append((rot, tr))
        if not op_data:
            op_data.append((np.eye(3), np.zeros(3)))

        result: dict[str, np.ndarray] = {}
        translation_groups = {}
        for mode in modes:
            key = str(mode.amplitude_key or mode.irrep_label)
            if not key:
                raise ValueError("DISPLAY BUSH mode has no stable amplitude key")
            parent_arrows = np.zeros((len(child), 3), dtype=float)
            assigned = np.zeros(len(child), dtype=bool)
            t_letter, t_orbit = str(mode.wyckoff_site or ""), str(getattr(mode, "wyckoff_orbit_id", "") or "")
            ident, prov = mode.mode_identity, mode.microscopic_provenance
            exact_k: tuple[str, ...] = ()
            validated = False
            if ident is not None and ident.status == "verified" and ident.source == "iso_microscopic" and len(ident.k_coordinates) == 3:
                exact_k = ident.k_coordinates
            elif ident is not None and ident.status == "partial":
                if prov is None or subgroup_context is None:
                    raise ValueError("partial microscopic mode requires source provenance and subgroup context before child-cell mapping")
                try:
                    validate_microscopic_distortion_mode_source(replace(mode, mode_identity=replace(ident, status="verified", reason=None)), subgroup_context)
                except ValueError as exc:
                    raise ValueError("partial microscopic mode source evidence is inconsistent") from exc
                if prov.query_order is None:
                    raise ValueError("partial microscopic mode query assignment is unresolved")
                _check_direct_bush_digests(mode, prov, "partial microscopic mode")
                exact_k, validated = ident.k_coordinates, True

            active_k: tuple[tuple[str, ...], ...] = ()
            if prov is not None and prov.source_active_k_coordinates:
                if subgroup_context is None:
                    raise ValueError("active-arm microscopic provenance requires subgroup context")
                if not validated:
                    try:
                        validate_microscopic_distortion_mode_source(mode, subgroup_context)
                    except ValueError as exc:
                        raise ValueError("active-arm microscopic source evidence is inconsistent") from exc
                    if prov.query_order is None:
                        raise ValueError("active-arm microscopic query assignment is unresolved")
                    if mode.microscopic_domain_extension is None:
                        _check_direct_bush_digests(mode, prov, "active-arm microscopic")
                recomp = resolve_active_k_star_coordinates(
                    prov.source_k_coordinates, prov.source_parent_sg, prov.source_direction_symbol, prov.source_column_index,
                    subgroup_translation_lattice=microscopic_subgroup_translation_lattice(subgroup_context),
                )
                if recomp.coordinates != prov.source_active_k_coordinates or recomp.resolution_kind != prov.source_active_k_resolution_kind:
                    raise ValueError("active-arm microscopic provenance disagrees with its exact VECTOR")
                active_k = prov.source_active_k_coordinates

            phase_arms: tuple[tuple[Fraction, Fraction, Fraction], ...] = ()
            p_tlat: _ExactTranslationLattice | None = None
            if exact_k:
                phase_arms = tuple(tuple(Fraction(v) for v in arm) for arm in active_k) if active_k else tuple(k_star_fraction_vectors(exact_k, ident.parent_sg if ident is not None else 0))  # type: ignore[assignment]
                psg = prov.source_parent_sg if prov is not None else ident.parent_sg  # type: ignore[union-attr]
                if (p_tlat := parent_t_lats.get(psg)) is None:
                    p_tlat = parent_t_lats[psg] = _make_exact_translation_lattice(centering_primitive_matrix(SpaceGroup.from_int_number(psg).symbol[0]), parent_lat)

            for letter, orbit_id, p_set, p_indices, sinfo in parent_groups:
                if (t_letter and letter != t_letter) or (t_orbit and orbit_id != t_orbit):
                    continue
                bushes = [b for b in mode.bush_modes if str(b.wyckoff_letter) == letter]
                if not bushes:
                    continue
                reps: list[tuple[np.ndarray, np.ndarray]] = []
                radii = []
                reconstruct = (
                    prov is not None and p_tlat is not None and bool(active_k)
                    and prov.source_active_k_resolution_kind == "exact_column_support"
                    and mode.microscopic_domain_extension is None
                    and any(any(row) for row in prov.source_component_half_steps)
                )
                if reconstruct and len(bushes) != len(prov.source_component_half_steps):
                    raise ValueError("ISO print precision does not cover this orbit")
                for row_index, b in enumerate(bushes):
                    if len(b.displacements) != 1:
                        raise ValueError("DISPLAY BUSH displacement columns must be split before child-cell mapping")
                    pt, arrow = self._resolve_rep_point(b, structure, p_indices, site_info=sinfo), np.asarray(b.displacements[0], dtype=float)
                    if pt.shape != (3,) or arrow.shape != (3,):
                        raise ValueError("BUSH point and displacement must be 3-vectors")
                    reps.extend((pt @ rot.T + tr, arrow @ rot.T) for rot, tr in op_data)
                    if reconstruct:
                        half = np.asarray(prov.source_component_half_steps[row_index], dtype=float)
                        radii.extend(half @ np.abs(rot.T) for rot, _ in op_data)

                g_children = [i for i, pi in enumerate(child_parent_idx) if pi in p_set]
                if not g_children:
                    continue
                half_steps = np.zeros_like(parent_arrows) if reconstruct else None
                rep_pts, rep_arrows = np.asarray([p for p, _ in reps], dtype=float), np.asarray([a for _, a in reps], dtype=float)
                diff = child_as_parent[g_children][:, None, :] - rep_pts[None, :, :]
                t_delta = diff @ t_inv
                if sub_fast:
                    hit_sub = np.linalg.norm((t_delta - np.rint(t_delta)) @ sub_t_cart, axis=2) <= cartesian_tolerance
                else:
                    hit_sub = np.array([[float(t_metric.get_distance_and_image(t_delta[ci, ri], np.zeros(3))[0]) <= cartesian_tolerance for ri in range(len(reps))] for ci in range(len(g_children))], dtype=bool)

                # Certified arm support can be a superset. A sign is safe only
                # if it holds for *every* arm, including all conjugates.
                signs = hit_sub.astype(np.int8)
                if phase_arms and p_tlat is not None:
                    p_cart = np.asarray(p_tlat.metric.matrix, dtype=float)
                    p_delta = diff @ p_tlat.inverse
                    if cartesian_tolerance * float(np.linalg.norm(np.linalg.inv(p_cart), ord=2)) < 0.45:
                        p_int = np.rint(p_delta)
                        pr, pc = np.nonzero((~hit_sub) & (np.linalg.norm((p_delta - p_int) @ p_cart, axis=2) <= cartesian_tolerance))
                        if pr.size > 0:
                            num_rows, dens = [], []
                            for arm in phase_arms:
                                ab = [sum(p_tlat.basis[r][c] * arm[c] for c in range(3)) for r in range(3)]
                                dlcm = math.lcm(ab[0].denominator, ab[1].denominator, ab[2].denominator)
                                num_rows.append([int(x * dlcm) for x in ab])
                                dens.append(dlcm)
                            coefficients = p_int[pr, pc]
                            bound = int(np.max(np.abs(coefficients))) * max(sum(map(abs, row)) for row in num_rows)
                            safe = max(bound, *dens, *(abs(x) for row in num_rows for x in row)) < 2**62
                            dtype = np.int64 if safe else object
                            integers = coefficients.astype(dtype) if safe else np.array(
                                [[int(x) for x in row] for row in coefficients], dtype=object)
                            denominators = np.asarray(dens, dtype=dtype)
                            phases = (integers @ np.asarray(num_rows, dtype=dtype).T) % denominators
                            unit = np.all(phases == 0, axis=1)
                            signs[pr[unit], pc[unit]] = 1
                            if active_k:
                                opposite = np.all(2 * phases == denominators, axis=1)
                                signs[pr[opposite], pc[opposite]] = -1
                    else:
                        rr, rc = np.nonzero(~hit_sub)
                        for ci, ri in zip(rr.tolist(), rc.tolist(), strict=True):
                            if (et := _snap_to_exact_translation(diff[ci, ri], p_tlat, cartesian_tolerance)) is not None:
                                signs[ci, ri] = _common_character(phase_arms, et, signed=bool(active_k))

                for ci, cidx in enumerate(g_children):
                    cols = np.flatnonzero(signs[ci])
                    if cols.size == 0:
                        raise ValueError(f"DISPLAY BUSH table does not cover child atom {cidx} in Wyckoff orbit {letter!r}")
                    m_arrows = rep_arrows[cols] * signs[ci, cols, None]
                    ref = m_arrows[0]
                    if cols.size > 1 and float(np.max(np.linalg.norm((m_arrows[1:] - ref) @ parent_lat, axis=1))) > cartesian_tolerance:
                        raise ValueError(f"DISPLAY BUSH representatives assign conflicting arrows to child atom {cidx}")
                    parent_arrows[cidx], assigned[cidx] = ref, True
                    if half_steps is not None:
                        half_steps[cidx] = radii[cols[0]]
                if half_steps is not None:
                    cache_key = (psg, tuple(g_children))
                    if cache_key not in translation_groups:
                        translation_groups[cache_key] = tuple(_translation_orbits(
                            child_as_parent, g_children, p_tlat, prov.source_subgroup_basis, cartesian_tolerance,
                        ))
                    for indices, translations in translation_groups[cache_key]:
                        parent_arrows[indices] = _project_printed_column(
                            parent_arrows[indices], half_steps[indices], translations, phase_arms,
                        )

            if not np.any(assigned):
                raise ValueError(f"DISPLAY BUSH mode {key!r} did not map to any child atom")
            scale = float(np.max(np.linalg.norm(parent_arrows, axis=1)))
            if scale <= 1e-12:
                raise ValueError(f"DISPLAY BUSH mode {key!r} is identically zero")
            result[key] = (parent_arrows / scale) @ inv_basis
        return result

    def map_microscopic_columns_to_supercell(
        self, structure: Structure, wyckoff_sites: list[dict], modes: Sequence[DistortionMode], basis_vectors: list[list[float]], *,
        subgroup_context: SubgroupInfo, frame_id: str, atom_ids: Sequence[str], atom_order_id: str | None = None,
        cartesian_tolerance: float = 1e-4, subgroup_operations: Sequence[object] | None = None,
        subgroup_translation_lattice: Sequence[Sequence[float]] | None = None,
    ) -> tuple[MappedMicroscopicColumn, ...]:
        if not str(frame_id).strip():
            raise ValueError("mapped microscopic target frame ID is required")
        t_aids = tuple(str(v).strip() for v in atom_ids)
        if not t_aids or any(not v for v in t_aids) or len(set(t_aids)) != len(t_aids):
            raise ValueError("mapped microscopic target atom IDs must be nonempty and unique")
        t_aoid = microscopic_atom_order_id(t_aids)
        if atom_order_id is not None and str(atom_order_id) != t_aoid:
            raise ValueError("mapped microscopic target atom-order ID does not match its atom IDs")
        ord_modes = list(modes)
        if not ord_modes:
            return ()
        keys = [str(m.amplitude_key or m.irrep_label) for m in ord_modes]
        if any(not k for k in keys) or len(keys) != len(set(keys)):
            raise ValueError("mapped microscopic amplitude keys must be nonempty and unique")
        mapped_basis = tuple(tuple(str(as_fraction(v)) for v in row) for row in basis_vectors)
        ext_bindings = []
        for mode in ord_modes:
            ident, prov = mode.mode_identity, mode.microscopic_provenance
            if ident is None or prov is None:
                raise ValueError("microscopic mode lacks verified source-column identity")
            validate_microscopic_distortion_mode_source(mode, subgroup_context)
            if mapped_basis != prov.source_subgroup_basis:
                raise ValueError("mapped child basis differs from microscopic query context")
            if (ext := mode.microscopic_domain_extension) is None:
                _check_direct_bush_digests(mode, prov, "direct microscopic", "displacements")
            elif ext.extended_column_digest != microscopic_bush_column_digest(mode.bush_modes):
                raise ValueError("domain extension does not match the current full column")
            ext_bindings.append((ident, prov, ext))
        validate_microscopic_domain_extension_bindings(ext_bindings)

        mapped = self.map_bush_modes_to_supercell(
            structure, wyckoff_sites, ord_modes, basis_vectors, cartesian_tolerance=cartesian_tolerance,
            subgroup_operations=subgroup_operations, subgroup_translation_lattice=subgroup_translation_lattice, subgroup_context=subgroup_context,
        )
        if set(mapped) != set(keys):
            raise ValueError("mapped microscopic output does not cover every source column")
        out = tuple(
            MappedMicroscopicColumn(
                mode_id=m.mode_identity.stable_token, amplitude_key=k, frame_id=str(frame_id), atom_order_id=t_aoid, atom_ids=t_aids,  # type: ignore[union-attr]
                displacements=mapped[k], mode_identity=m.mode_identity,
                provenance=m.microscopic_provenance.bind_mapping(frame_id=str(frame_id), atom_ids=t_aids),  # type: ignore[union-attr]
                domain_extension_evidence=m.microscopic_domain_extension, relation_status="canonical",
                current_over_canonical_signed_scale=1.0, cartesian_residual_angstrom=0.0,
            )
            for m, k in zip(ord_modes, keys, strict=True)
        )
        if len({c.mode_id for c in out}) != len(out):
            raise ValueError("mapped microscopic mode identities are not unique")
        return out

    def _resolve_rep_point(self, bush: BushMode, structure: Structure, indices: list[int], *, site_info: dict | None = None) -> np.ndarray:
        tokens = [str(t).strip() for t in (bush.point_raw or [])]
        if not tokens:
            return np.asarray(bush.point, dtype=float)
        if len(tokens) != 3 or any(not t for t in tokens):
            raise ValueError("BUSH point_raw must be one complete coordinate 3-vector")
        if not any(_has_letter(t) for t in tokens):
            exact_pt, printed_pt = self._eval_tokens(tokens, {}), np.asarray(bush.point, dtype=float)
            if printed_pt.shape != (3,) or not np.all(np.isfinite(printed_pt)) or not np.allclose(printed_pt, exact_pt, rtol=0.0, atol=1e-12):
                raise ValueError("numeric constant BUSH point differs from authoritative point_raw")
            return exact_pt
        reference = np.asarray(structure[indices[0]].frac_coords, dtype=float)
        params: dict[str, float] = {}
        if site_info is not None:
            if (raw_std := site_info.get("standard_representative_frac_coords")) is not None:
                std = np.asarray(raw_std, dtype=float)
                if std.shape != (3,) or not np.all(np.isfinite(std)):
                    raise ValueError("standard Wyckoff representative must be a finite fractional 3-vector")
                reference = std
            if (raw_params := site_info.get("standard_representative_parameters")) is not None:
                if not isinstance(raw_params, dict):
                    raise ValueError("standard Wyckoff representative parameters must be a mapping")
                try:
                    params = {str(k): float(v) for k, v in raw_params.items()}
                except (TypeError, ValueError) as exc:
                    raise ValueError("standard Wyckoff representative parameters must be numeric") from exc
                if not all(np.isfinite(v) for v in params.values()):
                    raise ValueError("standard Wyckoff representative parameters must be finite")
        letters = dict(params)
        for tok in tokens:
            for name in re.findall(r"[a-zA-Z]+", tok):
                if name not in letters:
                    if (axis := _LETTER_AXIS.get(name)) is None:
                        raise ValueError(f"unsupported BUSH coordinate parameter {name!r}")
                    letters[name] = float(reference[axis])
        pt = self._eval_tokens(tokens, letters)
        if pt.shape != (3,) or not np.all(np.isfinite(pt)):
            raise ValueError("resolved BUSH point must be one finite coordinate 3-vector")
        return pt

    @staticmethod
    def _eval_token(tok: str, letters: dict[str, float]) -> float:
        s = tok.replace(" ", "")
        if not s:
            raise ValueError("empty BUSH coordinate token")
        total, pos, first = 0.0, 0, True
        while pos < len(s):
            m = _TERM_RE.match(s, pos)
            if m is None or m.start() != pos or (not first and not m.group("sign")):
                raise ValueError(f"invalid BUSH coordinate token {tok!r}")
            coeff, alpha = m.group("coeff"), m.group("alpha") or m.group("bare_alpha")
            if alpha:
                if alpha not in letters:
                    raise ValueError(f"unresolved BUSH coordinate parameter {alpha!r}")
                base = letters[alpha] * (float(Fraction(coeff)) if coeff else 1.0)
            elif coeff is not None:
                base = float(Fraction(coeff))
            else:
                raise ValueError(f"invalid BUSH coordinate token {tok!r}")
            total += base if m.group("sign") != "-" else -base
            pos, first = m.end(), False
        return total

    @staticmethod
    def _eval_tokens(tokens: list[str], letters: dict[str, float]) -> np.ndarray:
        return np.asarray([DistortionMapper._eval_token(t, letters) for t in tokens], dtype=float)


def _has_letter(token: str) -> bool:
    return bool(re.search(r"[a-zA-Z]", str(token)))
